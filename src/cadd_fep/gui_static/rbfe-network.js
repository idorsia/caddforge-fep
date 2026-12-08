import { buildNetworkCanvas } from "../../assets/network-canvas.js";
import {
  createFilePicker,
  createPathOrFileInput,
  field,
  input,
  numberInput,
  row,
  section,
  sectionNote,
  textarea,
} from "../../assets/plugin_uikit.js";

const apiBase = () => `${window.__BASE_PATH__ || ""}/api/v1/ext/fep`;

const textNode = (tag, text = "") => {
  const el = document.createElement(tag);
  if (text) {
    el.textContent = text;
  }
  return el;
};

const makeButton = (label, tone = "default") => {
  const button = document.createElement("button");
  button.type = "button";
  button.textContent = label;
  button.style.border = "1px solid var(--border, #cbd5e1)";
  button.style.borderRadius = "0.55rem";
  button.style.padding = "0.45rem 0.8rem";
  button.style.background =
    tone === "primary" ? "var(--brand-dark, #0f766e)" : "var(--input-bg, #ffffff)";
  button.style.color = tone === "primary" ? "#ffffff" : "var(--ink, #0f172a)";
  button.style.cursor = "pointer";
  button.style.fontWeight = "600";
  return button;
};

const setStatus = (el, message, tone = "info") => {
  el.textContent = message || "";
  el.hidden = !message;
  if (tone === "error") {
    el.style.color = "var(--danger-dark, var(--danger, #b91c1c))";
  } else if (tone === "success") {
    el.style.color = "var(--brand-dark, #0f766e)";
  } else {
    el.style.color = "var(--muted, #475569)";
  }
};

const fetchJson = async (path, options = {}) => {
  const response = await fetch(`${apiBase()}${path}`, {
    credentials: "same-origin",
    ...options,
  });
  if (!response.ok) {
    const text = await response.text();
    throw new Error(text || `Request failed with status ${response.status}`);
  }
  return response.json();
};

const parseJsonObject = (raw, label) => {
  const text = (raw || "").trim();
  if (!text) {
    return {};
  }
  let parsed;
  try {
    parsed = JSON.parse(text);
  } catch (error) {
    throw new Error(`${label} must be valid JSON.`);
  }
  if (!parsed || typeof parsed !== "object" || Array.isArray(parsed)) {
    throw new Error(`${label} must be a JSON object.`);
  }
  return parsed;
};

const createMultiFilePicker = (accept = "") => {
  const picker = createFilePicker(accept);
  picker.fileInput.multiple = true;
  picker.fileInput.onchange = () => {
    const count = picker.fileInput.files?.length || 0;
    if (!count) {
      picker.fileName.textContent = "No files selected";
      return;
    }
    picker.fileName.textContent =
      count === 1 ? picker.fileInput.files[0].name : `${count} files selected`;
  };
  picker.fileName.textContent = "No files selected";
  return picker;
};

const createSharedInputPanel = () => {
  const panel = document.createElement("div");
  panel.style.display = "grid";
  panel.style.gap = "0.9rem";

  const proteinInput = createPathOrFileInput(".pdb", {
    pathPlaceholder: "/path/on/server/protein.pdb",
  });
  const ligandInput = createPathOrFileInput(".sdf", {
    pathPlaceholder: "/path/on/server/ligands.sdf",
  });
  const ligandFiles = createMultiFilePicker(".sdf");
  const ligandPaths = textarea("/path/on/server/ligands_a.sdf\n/path/on/server/ligands_b.sdf");
  ligandPaths.rows = 4;
  ligandPaths.style.resize = "vertical";
  const projectCompounds = textarea("proj_anchor_01\nproj_anchor_02");
  projectCompounds.rows = 3;
  projectCompounds.style.resize = "vertical";

  panel.appendChild(
    row([
      field("Protein PDB", proteinInput.wrap, {
        required: true,
        tip: "Shared aligned protein structure used for all ligands in this mode.",
      }),
      field("Primary ligand SDF", ligandInput.wrap, {
        required: true,
        tip: "This can contain one or many ligand records.",
      }),
    ])
  );
  panel.appendChild(
    row([
      field("Additional ligand SDF uploads", ligandFiles.wrap, {
        tip: "Optional list of extra SDF files. Each file may contain one or many ligands.",
      }),
      field("Additional ligand server paths", ligandPaths, {
        tip: "One SDF path per line.",
      }),
    ])
  );
  panel.appendChild(
    field("Project compound IDs", projectCompounds, {
      tip: "Optional explicit ligand IDs that should act as project centers.",
    })
  );
  panel.appendChild(
    sectionNote(
      "Provide one shared protein structure plus one or many ligand SDFs. Every ligand is assumed to already be in the protein frame."
    )
  );

  return {
    panel,
    appendToFormData(formData) {
      formData.append("input_mode", "shared");
      proteinInput.appendToFormData(formData, "protein_pdb_file", "protein_pdb_path");
      ligandInput.appendToFormData(formData, "ligand_sdf_file", "ligand_sdf_path");
      [...(ligandFiles.fileInput.files || [])].forEach((file) => {
        formData.append("ligand_sdf_files", file);
      });
      if ((ligandPaths.value || "").trim()) {
        formData.append("ligand_sdf_paths", ligandPaths.value);
      }
      if ((projectCompounds.value || "").trim()) {
        formData.append("project_compound_ids", projectCompounds.value);
      }
    },
    isValid() {
      const hasLigand =
        ligandInput.hasSelection() ||
        (ligandFiles.fileInput.files?.length || 0) > 0 ||
        !!(ligandPaths.value || "").trim();
      return proteinInput.hasSelection() && hasLigand;
    },
  };
};

const createComplexesInputPanel = () => {
  const panel = document.createElement("div");
  panel.style.display = "grid";
  panel.style.gap = "0.9rem";

  const rowsWrap = document.createElement("div");
  rowsWrap.style.display = "grid";
  rowsWrap.style.gap = "0.8rem";

  const addRowButton = makeButton("Add Complex Row");
  const projectCompounds = textarea("proj_anchor_01\nproj_anchor_02");
  projectCompounds.rows = 3;
  projectCompounds.style.resize = "vertical";

  const rowsState = [];

  const createRow = () => {
    const proteinInput = createPathOrFileInput(".pdb", {
      pathPlaceholder: "/path/on/server/complex_protein.pdb",
    });
    const ligandInput = createPathOrFileInput(".sdf", {
      pathPlaceholder: "/path/on/server/complex_ligand.sdf",
    });
    const ligandIndex = numberInput(0);
    ligandIndex.value = "0";
    const removeButton = makeButton("Remove");

    const card = section("Complex Entry");
    card.style.borderStyle = "dashed";
    const header = document.createElement("div");
    header.style.display = "flex";
    header.style.justifyContent = "space-between";
    header.style.alignItems = "center";
    header.appendChild(textNode("strong", `Complex ${rowsState.length + 1}`));
    header.appendChild(removeButton);
    card.appendChild(header);
    card.appendChild(
      row([
        field("Protein PDB", proteinInput.wrap, { required: true }),
        field("Ligand SDF", ligandInput.wrap, { required: true }),
        field("Ligand index", ligandIndex, {
          tip: "Index of the ligand record inside the SDF file for this complex.",
        }),
      ])
    );

    const rowState = { card, proteinInput, ligandInput, ligandIndex };
    removeButton.onclick = () => {
      const index = rowsState.indexOf(rowState);
      if (index >= 0) {
        rowsState.splice(index, 1);
      }
      card.remove();
    };
    rowsState.push(rowState);
    rowsWrap.appendChild(card);
  };

  addRowButton.onclick = createRow;
  createRow();

  panel.appendChild(rowsWrap);
  panel.appendChild(addRowButton);
  panel.appendChild(
    field("Project compound IDs", projectCompounds, {
      tip: "Optional explicit ligand IDs that should act as project centers.",
    })
  );
  panel.appendChild(
    sectionNote(
      "Each complex row expects an aligned protein PDB plus a ligand SDF from the same pose source."
    )
  );

  return {
    panel,
    appendToFormData(formData) {
      formData.append("input_mode", "complexes");
      const entries = rowsState.map((entry, index) => {
        const proteinFileField = `complex_${index + 1}_protein_file`;
        const ligandFileField = `complex_${index + 1}_ligand_file`;
        const entryPayload = {
          protein_mode: entry.proteinInput.isPathMode() ? "path" : "upload",
          protein_file_field: proteinFileField,
          protein_path: entry.proteinInput.getPath(),
          ligand_mode: entry.ligandInput.isPathMode() ? "path" : "upload",
          ligand_file_field: ligandFileField,
          ligand_path: entry.ligandInput.getPath(),
          ligand_index: Number(entry.ligandIndex.value || 0),
        };
        if (!entry.proteinInput.isPathMode() && entry.proteinInput.fileInput.files?.[0]) {
          formData.append(proteinFileField, entry.proteinInput.fileInput.files[0]);
        }
        if (!entry.ligandInput.isPathMode() && entry.ligandInput.fileInput.files?.[0]) {
          formData.append(ligandFileField, entry.ligandInput.fileInput.files[0]);
        }
        return entryPayload;
      });
      formData.append("complex_entries", JSON.stringify(entries));
      if ((projectCompounds.value || "").trim()) {
        formData.append("project_compound_ids", projectCompounds.value);
      }
    },
    isValid() {
      return rowsState.length > 0 && rowsState.every((entry) => {
        return entry.proteinInput.hasSelection() && entry.ligandInput.hasSelection();
      });
    },
  };
};

const createExistingFilePanel = ({
  accept = ".json",
  label,
  pathPlaceholder,
  fileField,
  pathField,
  note,
  inputMode,
}) => {
  const panel = document.createElement("div");
  panel.style.display = "grid";
  panel.style.gap = "0.8rem";
  const fileInput = createPathOrFileInput(accept, { pathPlaceholder });
  panel.appendChild(field(label, fileInput.wrap, { required: true }));
  panel.appendChild(sectionNote(note));
  return {
    panel,
    appendToFormData(formData) {
      if (inputMode) {
        formData.append("input_mode", inputMode);
      }
      fileInput.appendToFormData(formData, fileField, pathField);
    },
    isValid() {
      return fileInput.hasSelection();
    },
  };
};

const createExistingJsonPanel = (options) => createExistingFilePanel({ ...options, accept: ".json" });

const buildCanvasEditor = (options = {}) => {
  const request = options.request || fetchJson;
  const post = (operation, data) => request(`/openfe-rbfe-septop/network/${operation}`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(data),
  });
  return buildNetworkCanvas({
    ...options,
    scoreEdge: data => post("score-edge", data),
    saveNetwork: data => post("save", data),
  });
};

export {
  buildCanvasEditor,
  createComplexesInputPanel,
  createExistingFilePanel,
  createExistingJsonPanel,
  createSharedInputPanel,
  fetchJson,
  makeButton,
  parseJsonObject,
  setStatus,
  textNode,
};
