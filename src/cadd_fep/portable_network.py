"""Bind a portable edge selection to the two native network planners."""

from __future__ import annotations

from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

from caddforge.core.filesystem import file_sha256
from .host_settings import validate_host_settings, validate_overrides
from pydantic import BaseModel, ConfigDict, Field


class NetworkSelection(BaseModel):
    """Selection in planner order, bound to an exact serialized network."""

    model_config = ConfigDict(extra="forbid")
    edges: list[str] = Field(min_length=1)
    bundle_sha256: str = Field(pattern="^[0-9a-f]{64}$")


def inspect_abfe(name: str, path: Path, index: int, settings: dict[str, Any]) -> Any:
    """Bind a single ligand and receptor with the native zero-based default."""
    return inspect_input(name, path, index, {**settings, "operation_mode": "plan"})


def inspect_input(name: str, path: Path, index: int, settings: dict[str, Any]) -> Any:
    """Accept one prepared receptor and one ordered collection of positioned ligands."""
    from caddforge.host import Item

    # Older providers lack field-level callbacks. Still enforce the same policy.
    from caddforge_gui import host

    if not getattr(host, "HOST_SETTINGS_VALIDATION", False):
        validate_overrides(settings)
    if name == "network":
        if settings.get("operation_mode") != "run" or path.suffix != ".zip":
            raise ValueError("Select run and a previously published plan")
        return Item(format="zip", records=("network",))
    if settings.get("operation_mode") != "plan":
        raise ValueError("Select operation_mode plan for portable network editing")
    if name == "receptor":
        with path.open() as stream:
            atoms = models = 0
            for line in stream:
                models += line.startswith("MODEL ")
                atoms += line.startswith("ATOM  ")
        if path.suffix != ".pdb" or models > 1 or not atoms:
            raise ValueError("Select one prepared PDB receptor")
        return Item(format="pdb", records=("receptor",))
    from rdkit import Chem

    if path.suffix != ".sdf":
        raise ValueError("Select a positioned SDF collection")
    records = []
    with path.open("rb") as stream:
        for mol in Chem.ForwardSDMolSupplier(stream, removeHs=False):
            if (
                mol is None
                or not mol.GetNumConformers()
                or not mol.GetConformer().Is3D()
            ):
                raise ValueError("Every ligand must have a valid 3D pose")
            records.append(str(len(records) + 1))
    return Item(format="sdf", records=tuple(records))


def plan(config: Any) -> Any:
    """Use the standalone planner, keeping filesystem locations out of saved provenance."""
    from .openfe_rbfe.settings import RbfeConfig

    if config.operation_mode == "run":
        if isinstance(config, RbfeConfig):
            from .openfe_rbfe.network import load_bundle

            return load_bundle(config.network_bundle)
        from .rbfe import extract_network_bundle

        with TemporaryDirectory() as folder:
            return extract_network_bundle(
                config.existing_network_bundle_path, extract_dir=Path(folder)
            ).network
    if isinstance(config, RbfeConfig):
        from .openfe_rbfe.workflow import plan_network

        from .openfe_rbfe.network import read_ligands

        ids = [node.ligand_id for node in read_ligands(config.ligand_sdfs)]
        if len(ids) != len(set(ids)):
            raise ValueError("Duplicate Hybrid ligand identity")
        network = plan_network(config)
        if ids != [node.ligand_id for node in network.nodes]:
            raise ValueError("Changed Hybrid ligand order")
        return network
    from .openfe_rbfe_septop.workflow import OpenfeRbfeSeptopWorkflow

    workflow = OpenfeRbfeSeptopWorkflow(config)
    records = workflow._load_ligand_records()
    for i, record in enumerate(records, 1):
        record.source_key = f"ligands:{i}"
    return workflow._planner().build_network(
        tool_name=workflow.tool_name, records=records
    )


def state(config: Any) -> dict[str, Any]:
    """Provide only view data and producer-generated edge identities."""
    return projection(config, plan(config))


def diagram(smiles: str) -> str:
    """Render a bounded static molecular diagram on the planning host."""
    from base64 import b64encode
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D

    canvas = rdMolDraw2D.MolDraw2DCairo(200, 128)
    canvas.DrawMolecule(Chem.MolFromSmiles(smiles))
    canvas.FinishDrawing()
    return b64encode(canvas.GetDrawingText()).decode("ascii")


def validate_edges(network: Any) -> None:
    if not network.edges or len(network.edges) != len(
        {edge.edge_id for edge in network.edges}
    ):
        raise ValueError("A network requires uniquely identified transformations")


def projection(config: Any, network: Any) -> dict[str, Any]:
    validate_edges(network)
    selection = config.portable_network
    frozen = config.operation_mode == "run"
    return {
        "frozen": frozen,
        "network": file_sha256(retained_path(config)) if frozen else None,
        "protocol": "Hybrid" if hasattr(network, "minimum_score") else "SepTop",
        "receptor": None if frozen else file_sha256(config.protein_pdb),
        "ligands": None if frozen else file_sha256(config.ligand_sdfs[0]),
        "nodes": [
            {
                "id": node.ligand_id,
                "label": node.display_name,
                "charge": node.formal_charge,
                "smiles": node.canonical_smiles,
                "diagram": diagram(node.canonical_smiles),
                "record": getattr(node, "source_record_index", i),
            }
            for i, node in enumerate(network.nodes, 1)
        ],
        "edges": [
            {
                "id": edge.edge_id,
                "source": edge.source_id,
                "target": edge.target_id,
                "mapping": sorted(
                    [a, b] for a, b in getattr(edge, "atom_map", {}).items()
                ),
                "score": str(edge.score) if hasattr(edge, "score") else None,
                "weak": getattr(edge, "score", 1)
                < getattr(network, "minimum_score", 0),
            }
            for edge in network.edges
        ],
        "selected": selection.edges
        if selection and not frozen
        else [
            e.edge_id
            for e in network.edges
            if frozen or getattr(e, "score", 1) >= getattr(network, "minimum_score", 0)
        ],
    }


def choose(network: Any, selected: list[str]) -> Any:
    """Reject stale endpoints and implicit loss of a connected component."""
    import networkx as nx

    validate_edges(network)
    edges = [e for e in network.edges if e.edge_id in selected]
    if not edges or [e.edge_id for e in edges] != selected:
        raise ValueError("Select transformations in the displayed order")

    def components(items: list) -> set[frozenset]:
        graph = nx.Graph()
        graph.add_nodes_from(node.ligand_id for node in network.nodes)
        graph.add_edges_from((e.source_id, e.target_id) for e in items)
        return {frozenset(group) for group in nx.connected_components(graph)}

    if components(edges) != components(network.edges):
        raise ValueError("Keep each planned ligand component connected")
    network.edges = edges
    if hasattr(network, "minimum_score"):
        from .openfe_rbfe.planner import validate_review

        for edge in edges:
            if edge.score < network.minimum_score:
                edge.weak_accepted = True
        network.selected_edge_ids = [e.edge_id for e in edges]
        validate_review(network, execution=True)
    else:
        network.metadata["edge_count"] = len(edges)
    return network


def patch(config: Any, edited: dict[str, Any]) -> dict[str, Any]:
    """Recompute the proposal from immutable inputs and hash the accepted archive."""
    from caddforge.host.catalog import fingerprint

    network = plan(config)
    expected = projection(config, network)
    selected = edited.pop("selected", None)
    expected.pop("selected")
    if fingerprint(edited) != fingerprint(expected) or not isinstance(selected, list):
        raise ValueError("Network changed during editing")
    if config.operation_mode == "run":
        if selected != [e.edge_id for e in network.edges]:
            raise ValueError(
                "Retained transformations cannot be edited during sampling"
            )
        return {
            "portable_network": NetworkSelection(
                edges=selected, bundle_sha256=file_sha256(retained_path(config))
            ).model_dump()
        }
    try:
        choose(network, selected)
    except ValueError as error:
        from pydantic import ValidationError
        from pydantic_core import PydanticCustomError

        raise ValidationError.from_exception_data(
            "NetworkSelection",
            [
                {
                    "loc": ("portable_network", "edges"),
                    "type": PydanticCustomError(
                        "invalid_selection", "Keep each component connected"
                    ),
                    "input": None,
                }
            ],
        ) from error
    with TemporaryDirectory() as directory:
        path = Path(directory) / "network.zip"
        if hasattr(network, "minimum_score"):
            from .openfe_rbfe.network import save_bundle

            save_bundle(network, path)
        else:
            from .rbfe import save_network_bundle

            save_network_bundle(network, bundle_path=path)
        selection = NetworkSelection(edges=selected, bundle_sha256=file_sha256(path))
    return {"portable_network": selection.model_dump(mode="json")}


def retained_path(config: Any) -> Path:
    return (
        getattr(config, "network_bundle", None) or config.existing_network_bundle_path
    )


def verify_inputs(config: Any, job: Any) -> None:
    """Reject changed inputs on the worker, including changes lost in normalization."""
    if "host_review" not in job.metadata:
        return
    if config.operation_mode == "run":
        digest = file_sha256(retained_path(config))
        if (
            not config.portable_network
            or config.portable_network.bundle_sha256 != digest
            or job.metadata.get("host_input_sha256") != {"network": [digest]}
        ):
            raise ValueError("Retained plan differs from reviewed plan")
        return
    if (
        config.operation_mode != "plan"
        or config.portable_network is None
        or job.metadata.get("host_input_sha256")
        != {
            "receptor": [file_sha256(config.protein_pdb)],
            "ligands": [file_sha256(path) for path in config.ligand_sdfs],
        }
    ):
        raise ValueError("Prepared inputs differ from the Host review")


def verify(config: Any, path: Path) -> None:
    """Check the published plan against the editor receipt."""
    if file_sha256(path) != config.portable_network.bundle_sha256:
        raise ValueError("Published network differs from the reviewed bundle")


def configure(tool: type) -> None:
    """Expose planning and reviewed publication without enabling sampling."""
    from caddforge.core import InputPort, OutputPort
    from caddforge.host import (
        Capabilities,
        Cardinality,
        InputSemantics,
        OutputSemantics,
    )

    from caddforge.host import RetainedSource
    from .host_results import outputs

    tool.validate_host_settings = staticmethod(validate_host_settings)
    spec = tool.host_spec
    hybrid = tool.name == "rbfe"
    if tool.name == "openfe-abfe":
        tool.inspect_host_input = staticmethod(inspect_abfe)
        tool.host_input_ports = (
            InputPort(
                "receptor",
                "file",
                "protein_pdb",
                semantics=InputSemantics("prepared receptor", ("pdb",)),
            ),
            InputPort(
                "ligand",
                "file",
                "ligand_sdf",
                semantics=InputSemantics("one positioned ligand", ("sdf",)),
            ),
        )
        import caddforge.host as host
        if not getattr(host, "PRODUCER_REVIEW_VERSION", 0):
            tool.host_output_ports = outputs()
            tool.host_spec = spec.model_copy(update=dict(
                editable=("settings_overrides","run_quickrun","protocol_repeats"),
                setup=Capabilities(required=("workbench.v1",)),
                execution=Capabilities(),results=Capabilities()))
            return
        from .openfe_abfe.portable import review_inputs,FIELDS
        from caddforge.host import Column
        tool.review_host_inputs=staticmethod(review_inputs)
        tool.host_output_ports = outputs()+(
            OutputPort("diagnostics","file","abfe_diagnostics",required=False,
                semantics=OutputSemantics("Recorded convergence and state matrices","csv","table",
                    columns=tuple(Column(key,key.replace("_"," ")) for key in FIELDS))),
            OutputPort("effective_settings","file","effective_settings",required=False,
                semantics=OutputSemantics("Resolved OpenFE protocol","json","artifact")),
            OutputPort("preparation","file","abfe_overview",required=False,
                semantics=OutputSemantics("Preparation and sampling limitations","json","artifact")),
        )
        tool.host_spec = spec.model_copy(
            update=dict(
                editable=("settings_overrides", "run_quickrun", "protocol_repeats"),
                setup=Capabilities(required=("workbench.v1","producer-review.v1")),
                execution=Capabilities(),
                results=Capabilities(),
            )
        )
        return
    tool.host_editor_module = "portable-network.js"
    tool.host_editor_fields = ("portable_network",)
    tool.host_editor_state = staticmethod(state)
    tool.host_editor_patch = staticmethod(patch)
    tool.inspect_host_input = staticmethod(inspect_input)
    tool.host_spec = spec.model_copy(
        update={
            "editable": ("operation_mode", "portable_network", "settings_overrides"),
            "retained_inputs": {
                "network": (
                    RetainedSource(
                        tool="fep/" + tool.name, result_path_key="network_bundle"
                    ),
                )
            },
            "setup": Capabilities(required=("editor.v1",)),
            "execution": Capabilities(),
            "results": Capabilities(),
        }
    )
    tool.host_input_ports = (
        InputPort(
            "receptor",
            "file",
            "protein_pdb",
            required=False,
            semantics=InputSemantics(
                "prepared receptor",
                ("pdb",),
                alternative_group="source",
                constraints=(
                    "Plan with receptor and ligands. Run only a retained network.",
                ),
            ),
        ),
        InputPort(
            "ligands",
            "file",
            "ligand_sdfs",
            required=False,
            semantics=InputSemantics(
                "positioned ligands",
                ("sdf",),
                binding="files",
                records_per_item=Cardinality(2, None),
                ordered=True,
            ),
        ),
        InputPort(
            "network",
            "file",
            "network_bundle" if hybrid else "existing_network_bundle_path",
            required=False,
            semantics=InputSemantics(
                "retained plan for sampling",
                ("zip",),
                alternative_group="source",
                constraints=(
                    "Set operation_mode to run to sample every retained edge. Do not bind additional structures.",
                ),
            ),
        ),
    )
    tool.host_output_ports = (
        OutputPort(
            "network_bundle",
            "file",
            "network_bundle",
            semantics=OutputSemantics(
                "reviewed " + tool.name + " network", "zip", "artifact", reusable=True
            ),
        ),
        *outputs(hybrid),
    )
