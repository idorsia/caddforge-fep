"""Registered CADDForge ports for hybrid RBFE."""

from caddforge.core import ArtifactKind, InputPort, OutputPort, ToolPlugin

from .settings import RbfeConfig
from .workflow import RESUME, RbfeWorkflow


class RbfeTool(ToolPlugin):
    section = "fep"
    name = "rbfe"
    config_cls = RbfeConfig
    workflow_cls = RbfeWorkflow
    resume_spec = RESUME
    input_ports = (
        InputPort("network", ArtifactKind.FILE, "network_bundle", required=False),
        InputPort(
            "receptor", ArtifactKind.PROTEIN_STRUCTURE, "protein_pdb", required=False
        ),
        InputPort(
            "ligands", ArtifactKind.MOLECULE_COLLECTION, "ligand_sdfs", required=False
        ),
        InputPort(
            "cofactors",
            ArtifactKind.MOLECULE_COLLECTION,
            "cofactor_sdfs",
            required=False,
        ),
        InputPort(
            "input_networks", ArtifactKind.FILE, "input_networks", required=False
        ),
    )
    output_ports = (
        OutputPort("network", ArtifactKind.FILE, "network_bundle"),
        OutputPort(
            "transformations",
            ArtifactKind.FILE,
            "transformation_manifest",
            required=False,
        ),
        OutputPort("edge_results", ArtifactKind.FILE, "edges", required=False),
        OutputPort("repeat_results", ArtifactKind.FILE, "repeats", required=False),
        OutputPort(
            "ligand_ranking", ArtifactKind.FILE, "ligand_ranking", required=False
        ),
        OutputPort("cycles", ArtifactKind.FILE, "cycles", required=False),
        OutputPort("diagnostics", ArtifactKind.FILE, "view_index", required=False),
    )
