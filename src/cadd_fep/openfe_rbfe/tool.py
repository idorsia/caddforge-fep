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
        InputPort(
            "affinity_dataset",
            ArtifactKind.MOLECULE_COLLECTION,
            "validation_sdf",
            required=False,
        ),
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
        OutputPort("network", ArtifactKind.FILE, "network_bundle", required=False),
        OutputPort(
            "recommended_network",
            ArtifactKind.FILE,
            "recommended_network_bundle",
            required=False,
        ),
        OutputPort(
            "topology_report", ArtifactKind.FILE, "topology_report", required=False
        ),
        OutputPort(
            "affinity_records", ArtifactKind.FILE, "affinity_records", required=False
        ),
        OutputPort(
            "reference_comparisons",
            ArtifactKind.FILE,
            "reference_comparisons",
            required=False,
        ),
        OutputPort(
            "affinity_comparison",
            ArtifactKind.FILE,
            "affinity_comparison",
            required=False,
        ),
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


from ..requirements import register

register(RbfeTool)
