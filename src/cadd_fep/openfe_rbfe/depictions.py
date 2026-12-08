"""2D depictions of exact prepared ligand identities."""

from __future__ import annotations


def picture(node, mapping=(), *, png: bool = False) -> str | bytes:
    return molecule_picture(node.molecule(), mapping, png=png)


def molecule_picture(mol, mapping=(), *, png: bool = False) -> str | bytes:
    """Render a supplied RDKit molecule using the common network depiction style."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    if not mapping:
        mol = Chem.RemoveHs(mol)
    rdDepictor.Compute2DCoords(mol)
    width, height = (600, 420) if mapping else (230, 153)
    drawer_type = rdMolDraw2D.MolDraw2DCairo if png else rdMolDraw2D.MolDraw2DSVG
    drawer = drawer_type(width, height)
    options = drawer.drawOptions()
    options.clearBackground = png
    if mapping:
        options.addAtomIndices = True
        options.fixedFontSize = 22
        options.annotationFontScale = 0.85
        options.setAnnotationColour((0.12, 0.18, 0.24))
    drawer.DrawMolecule(mol, highlightAtoms=list(mapping))
    drawer.FinishDrawing()
    return drawer.GetDrawingText()
