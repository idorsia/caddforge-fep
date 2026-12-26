"""FEP tool plugin wiring."""

from __future__ import annotations

from caddforge.core import (
    ArtifactKind,
    InputCompressionPolicy,
    InputPort,
    OutputPort,
    ToolPlugin,
)

from .openfe_abfe.workflow import OpenfeAbfeConfig, OpenfeAbfeWorkflow
from .openfe_rbfe_septop.workflow import (
    OpenfeRbfeSeptopConfig,
    OpenfeRbfeSeptopWorkflow,
)


class OpenfeAbfeTool(ToolPlugin):
    """Plugin entry class for OpenFE ABFE calculations."""

    section = "fep"
    name = "openfe-abfe"
    config_cls = OpenfeAbfeConfig
    workflow_cls = OpenfeAbfeWorkflow
    input_ports = (
        InputPort("ligand", ArtifactKind.MOLECULE_COLLECTION, "ligand_sdf"),
        InputPort("protein", ArtifactKind.PROTEIN_STRUCTURE, "protein_pdb"),
    )

    output_ports = (
        OutputPort("transformation", ArtifactKind.FILE, "transformation_json"),
        OutputPort("results", ArtifactKind.FILE, "results_json", required=False),
        OutputPort("analysis", ArtifactKind.FILE, "gui_analysis_manifest", required=False),
        OutputPort("effective_settings", ArtifactKind.FILE, "effective_settings", required=False),
    )


class OpenfeRbfeSeptopTool(ToolPlugin):
    """Plugin entry class for OpenFE SepTop RBFE calculations."""

    section = "fep"
    name = "openfe-rbfe-septop"
    config_cls = OpenfeRbfeSeptopConfig
    workflow_cls = OpenfeRbfeSeptopWorkflow
    input_ports = (
        InputPort("ligand", ArtifactKind.MOLECULE_COLLECTION, "ligand_sdf", required=False),
        InputPort("ligands", ArtifactKind.MOLECULE_COLLECTION, "ligand_sdfs", required=False),
        InputPort("protein", ArtifactKind.PROTEIN_STRUCTURE, "protein_pdb", required=False),
        InputPort(
            "existing_network",
            ArtifactKind.FILE,
            "existing_network_path",
            required=False,
            compression=InputCompressionPolicy.NATIVE,
        ),
        InputPort(
            "existing_network_bundle",
            ArtifactKind.FILE,
            "existing_network_bundle_path",
            required=False,
        ),
        InputPort(
            "existing_transformations_manifest",
            ArtifactKind.FILE,
            "existing_transformations_manifest_path",
            required=False,
            compression=InputCompressionPolicy.NATIVE,
        ),
        InputPort(
            "complex_ligands",
            ArtifactKind.MOLECULE_COLLECTION,
            "complexes",
            required=False,
            runtime_selector="complexes[].ligand_sdf",
        ),
        InputPort(
            "complex_proteins",
            ArtifactKind.PROTEIN_STRUCTURE,
            "complexes",
            required=False,
            runtime_selector="complexes[].protein_pdb",
        ),
    )

    output_ports = (
        OutputPort("network", ArtifactKind.FILE, "network_json", required=False),
        OutputPort("network_depictions", ArtifactKind.DIRECTORY, "network_depictions", required=False),
        OutputPort("network_bundle", ArtifactKind.FILE, "network_bundle", required=False),
        OutputPort("transformations", ArtifactKind.FILE, "transformation_manifest"),
        OutputPort("edge_records", ArtifactKind.DIRECTORY, "edge_records", required=False),
    )


from .requirements import register

register(OpenfeAbfeTool)
register(OpenfeRbfeSeptopTool)


from .abfe_extension.workflow import ExtensionConfig, ExtensionWorkflow


class OpenfeAbfeExtensionTool(ToolPlugin):
    """Additional sampling of existing states in a verified ABFE lineage."""

    section = "fep"
    name = "openfe-abfe-extend"
    config_cls = ExtensionConfig
    workflow_cls = ExtensionWorkflow
    input_ports = ()
    output_ports = tuple(OutputPort(key, ArtifactKind.FILE, key) for key in ("lineage", "reporter", "checkpoint"))


register(OpenfeAbfeExtensionTool)
