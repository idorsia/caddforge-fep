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
import { arrangeCards, cardLink, cardSize, moveCard, nearestOpenPosition } from "./rbfe-canvas-layout.js";
import { connectFullscreen } from "./rbfe-canvas-fullscreen.js";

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

const buildSummaryText = (network) => {
  if (!network) {
    return "";
  }
  const chargeBuckets = new Map();
  network.nodes.forEach((node) => {
    const items = chargeBuckets.get(node.formal_charge) || [];
    items.push(node.ligand_id);
    chargeBuckets.set(node.formal_charge, items);
  });
  const lines = [
    "SepTop RBFE Ligand Network Summary",
    "",
    `Total ligands: ${network.nodes.length}`,
    `Total edges: ${network.edges.length}`,
    "",
    "Formal charge buckets:",
  ];
  [...chargeBuckets.keys()]
    .sort((a, b) => a - b)
    .forEach((charge) => {
      const ligands = [...chargeBuckets.get(charge)].sort();
      lines.push(`- charge ${charge}: ${ligands.length} ligands -> ${ligands.join(", ")}`);
    });
  lines.push("", "Edges:");
  network.edges.forEach((edge) => {
    const clash = edge.scores?.shared_protein_clash_score ?? "n/a";
    const result = edge.result?.label ? `, ${edge.result.label}` : "";
    lines.push(
      `- ${edge.source_id} -> ${edge.target_id} [${edge.edge_kind}, similarity=${edge.scores?.similarity ?? "n/a"}, shared_clash=${clash}${result}]`
    );
  });
  return `${lines.join("\n")}\n`;
};

const reasonLabel = (reason) => {
  const labels = {
    connected_to_existing_network: "Connected to the existing network",
    connected_via_new_ligands: "Connected through newly added ligands",
    no_existing_nodes: "No existing ligands were available",
    formal_charge_mismatch: "No existing ligand has the same formal charge",
    below_compatibility_threshold: "Best same-charge match is below the compatibility threshold",
    exceeds_clash_threshold: "Best same-charge match exceeds the shared protein clash threshold",
    new_only_component: "Only connected to newly added ligands",
    no_edge_selected: "No edge was selected by the planner",
    not_connected_to_existing_network: "Not connected to the existing network",
    manual_override: "Connected manually",
  };
  return labels[reason] || String(reason || "No reason reported").replaceAll("_", " ");
};

const enforceMinimumNodeSpacing = (network, minSpacing = 250) => {
  if (!network?.nodes?.length) {
    return;
  }
  const nodes = network.nodes.filter(
    (node) => Number.isFinite(Number(node.layout_x)) && Number.isFinite(Number(node.layout_y))
  );
  if (nodes.length < 2) {
    return;
  }

  const centerX =
    nodes.reduce((sum, node) => sum + Number(node.layout_x), 0) / nodes.length;
  const centerY =
    nodes.reduce((sum, node) => sum + Number(node.layout_y), 0) / nodes.length;
  const minSpacingSquared = minSpacing * minSpacing;

  for (let iteration = 0; iteration < 80; iteration += 1) {
    let moved = false;
    for (let i = 0; i < nodes.length; i += 1) {
      for (let j = i + 1; j < nodes.length; j += 1) {
        const a = nodes[i];
        const b = nodes[j];
        let dx = Number(b.layout_x) - Number(a.layout_x);
        let dy = Number(b.layout_y) - Number(a.layout_y);
        let distSquared = (dx * dx) + (dy * dy);
        if (distSquared >= minSpacingSquared) {
          continue;
        }

        if (distSquared < 1e-6) {
          const angle = ((i + j + 1) * Math.PI) / Math.max(3, nodes.length);
          dx = Math.cos(angle);
          dy = Math.sin(angle);
          distSquared = 1;
        }

        const dist = Math.sqrt(distSquared);
        const overlap = (minSpacing - dist) / 2;
        const ux = dx / dist;
        const uy = dy / dist;

        a.layout_x = Number(a.layout_x) - (ux * overlap);
        a.layout_y = Number(a.layout_y) - (uy * overlap);
        b.layout_x = Number(b.layout_x) + (ux * overlap);
        b.layout_y = Number(b.layout_y) + (uy * overlap);
        moved = true;
      }
    }
    if (!moved) {
      break;
    }
  }

  nodes.forEach((node) => {
    node.layout_x = Math.max(140, Math.min(4660, Number(node.layout_x)));
    node.layout_y = Math.max(120, Math.min(3480, Number(node.layout_y)));
    node.properties = {
      ...(node.properties || {}),
      layout_x: Number(node.layout_x),
      layout_y: Number(node.layout_y),
    };
  });

  const relaxedCenterX =
    nodes.reduce((sum, node) => sum + Number(node.layout_x), 0) / nodes.length;
  const relaxedCenterY =
    nodes.reduce((sum, node) => sum + Number(node.layout_y), 0) / nodes.length;
  const shiftX = centerX - relaxedCenterX;
  const shiftY = centerY - relaxedCenterY;
  nodes.forEach((node) => {
    node.layout_x = Math.max(140, Math.min(4660, Number(node.layout_x) + shiftX));
    node.layout_y = Math.max(120, Math.min(3480, Number(node.layout_y) + shiftY));
    node.properties = {
      ...(node.properties || {}),
      layout_x: Number(node.layout_x),
      layout_y: Number(node.layout_y),
    };
  });
};

const buildCanvasEditor = (options = {}) => {
  const controller = new AbortController();
  const request = options.request || fetchJson;
  const workbench = options.hostManaged;
  let stopFullscreen, resizeObserver;
  let signature = "", history = [], future = [], recordHistory = true;
  const root = document.createElement("div");
  root.style.display = "grid";
  root.style.gap = "0.9rem";

  const toolbar = document.createElement("div");
  toolbar.style.display = "flex";
  toolbar.style.gap = "0.6rem";
  toolbar.style.flexWrap = "wrap";
  toolbar.style.alignItems = "center";

  const zoomOutButton = makeButton("−");
  const zoomInButton = makeButton("+");
  const fitButton = makeButton("Fit");
  const arrangeButton = makeButton("Arrange");
  const layoutMode = document.createElement("select");
  layoutMode.className = "btn";
  layoutMode.setAttribute("aria-label", "Network layout");
  layoutMode.add(new Option("Connected layout", "connected"));
  layoutMode.add(new Option("Compact grid", "grid"));
  const fullscreenButton = makeButton("Full screen");
  zoomOutButton.setAttribute("aria-label", "Zoom out");
  zoomInButton.setAttribute("aria-label", "Zoom in");
  const createEdgeButton = makeButton("Create Edge");
  const deleteEdgeButton = makeButton("Delete Edge");
  const undoButton = makeButton("Undo");
  const redoButton = makeButton("Redo");
  if (options.hostManaged) toolbar.append(undoButton, redoButton);
  const saveButton = makeButton("Save Network", "primary");
  const savePathInput = input("text", "/path/to/ligand_network.json");
  savePathInput.style.minWidth = "24rem";
  savePathInput.style.maxWidth = "100%";
  toolbar.appendChild(zoomOutButton);
  toolbar.appendChild(zoomInButton);
  toolbar.appendChild(fitButton);
  toolbar.appendChild(createEdgeButton);
  toolbar.appendChild(deleteEdgeButton);
  if (!options.hostManaged) toolbar.appendChild(textNode("span", "Save path:"));
  toolbar.appendChild(savePathInput);
  toolbar.appendChild(saveButton);

  const actionStatus = textNode("div", workbench ? "" : "Load or generate a network to start editing.");
  actionStatus.hidden = workbench;
  actionStatus.style.fontSize = "0.9rem";

  const viewport = document.createElement("div");
  viewport.style.position = "relative";
  viewport.style.height = "760px";
  viewport.style.overflow = "hidden";
  viewport.style.border = "1px solid var(--border, #e2e8f0)";
  viewport.style.borderRadius = "0.8rem";
  viewport.style.background =
    "radial-gradient(circle at 1px 1px, rgba(15,118,110,0.09) 1px, transparent 0)";
  viewport.style.backgroundSize = "22px 22px";
  viewport.style.cursor = "grab";

  const scene = document.createElement("div");
  scene.style.position = "absolute";
  scene.style.left = "0";
  scene.style.top = "0";
  scene.style.width = "4800px";
  scene.style.height = "3600px";
  scene.style.transformOrigin = "0 0";

  const edgeLayer = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  const arrowId = "rbfe-arrow-" + Math.random().toString(36).slice(2);
  edgeLayer.setAttribute("viewBox", "0 0 4800 3600");
  edgeLayer.setAttribute("width", "4800");
  edgeLayer.setAttribute("height", "3600");
  edgeLayer.style.position = "absolute";
  edgeLayer.style.inset = "0";
  edgeLayer.style.overflow = "visible";

  const nodeLayer = document.createElement("div");
  nodeLayer.style.position = "absolute";
  nodeLayer.style.inset = "0";
  nodeLayer.style.pointerEvents = "none";

  const emptyState = textNode(
    "div",
    "No ligand network is currently loaded. Use Step 1 to generate or load one."
  );
  emptyState.style.position = "absolute";
  emptyState.style.top = "50%";
  emptyState.style.left = "50%";
  emptyState.style.transform = "translate(-50%, -50%)";
  emptyState.style.color = "var(--muted, #64748b)";
  emptyState.style.fontWeight = "600";

  scene.appendChild(edgeLayer);
  scene.appendChild(nodeLayer);
  viewport.appendChild(scene);
  viewport.appendChild(emptyState);

  const detailsGrid = document.createElement("div");
  detailsGrid.style.display = "grid";
  detailsGrid.style.gap = "0.9rem";
  detailsGrid.style.gridTemplateColumns = "repeat(auto-fit, minmax(280px, 1fr))";

  const selectionPanel = section("Selection");
  const selectionBody = document.createElement("div");
  selectionBody.style.display = "grid";
  selectionBody.style.gap = "0.55rem";
  selectionPanel.appendChild(selectionBody);

  const summaryPanel = section("Network Summary");
  const summaryBody = document.createElement("pre");
  summaryBody.style.margin = "0";
  summaryBody.style.whiteSpace = "pre-wrap";
  summaryBody.style.background = "var(--panel-soft, #f8fafc)";
  summaryBody.style.borderRadius = "0.6rem";
  summaryBody.style.padding = "0.8rem";
  summaryBody.style.maxHeight = "260px";
  summaryBody.style.overflow = "auto";
  summaryPanel.appendChild(summaryBody);

  const extensionPanel = section("Extension Report");
  const extensionBody = document.createElement("div");
  extensionBody.style.display = "grid";
  extensionBody.style.gap = "0.65rem";
  extensionPanel.appendChild(extensionBody);

  detailsGrid.appendChild(selectionPanel);
  detailsGrid.appendChild(summaryPanel);
  detailsGrid.appendChild(extensionPanel);

  root.appendChild(toolbar);
  root.appendChild(actionStatus);
  root.appendChild(viewport);
  root.appendChild(detailsGrid);

  const state = {
    network: null,
    savedPath: null,
    manifestPath: null,
    summaryPath: null,
    edgeRecordsPath: null,
    extensionReport: null,
    selectedNodeIds: [],
    selectedEdgeId: null,
    panX: 120,
    panY: 80,
    zoom: 1,
    fitted: true,
  };

  let interaction = null;
  const visibleCards = new Map();
  const redrawLinks = new Map();
  const positionCard = (card, node) => {
    card.style.left = `${node.layout_x}px`;
    card.style.top = `${node.layout_y}px`;
  };

  function arrange(network, reset = false) {
    const aspect = viewport.clientHeight ? viewport.clientWidth / viewport.clientHeight : 1.5;
    arrangeCards(network, { reset, mode: layoutMode.value, aspect: Math.max(0.6, Math.min(3, aspect)) });
  }

  const edgeCenter = (edge, nodesById) => {
    const source = nodesById.get(edge.source_id);
    const target = nodesById.get(edge.target_id);
    if (!source || !target) return null;
    return {
      source,
      target,
      mx: (Number(source.layout_x) + Number(target.layout_x)) / 2,
      my: (Number(source.layout_y) + Number(target.layout_y)) / 2,
    };
  };

  const applyTransform = () => {
    scene.style.transform = `translate(${state.panX}px, ${state.panY}px) scale(${state.zoom})`;
  };

  const setNetwork = (payload) => {
    history = []; future = []; signature = "";
    state.network = payload?.network || null;
    if (workbench) {
      arrange(state.network);
      setStatus(actionStatus, "");
    } else {
      enforceMinimumNodeSpacing(state.network);
    }
    state.savedPath = payload?.saved_path || null;
    state.manifestPath = payload?.transformations_manifest_path || null;
    state.summaryPath = payload?.summary_path || null;
    state.edgeRecordsPath = payload?.edge_records_path || null;
    state.extensionReport = payload?.extension_report || null;
    state.selectedNodeIds = [];
    state.selectedEdgeId = null;
    if (state.savedPath) {
      savePathInput.value = state.savedPath;
    }
    summaryBody.textContent =
      payload?.summary_text || buildSummaryText(state.network) || "No network summary available.";
    render();
    requestAnimationFrame(() => { if(!controller.signal.aborted) fitButton.click(); });
  };

  const getNetwork = () => state.network;
  const getSavedPath = () => state.savedPath;
  const getManifestPath = () => state.manifestPath;
  const getEdgeRecordsPath = () => state.edgeRecordsPath;

  const extensionItemForNode = (nodeId) => state.extensionReport?.compounds?.[nodeId] || null;

  const isNewExtensionEdge = (edgeId) => {
    return Boolean(state.extensionReport?.new_edge_ids?.includes(edgeId));
  };

  const existingEdgeBetween = (sourceId, targetId) => {
    return Boolean(
      state.network?.edges?.some((edge) => {
        return (
          (edge.source_id === sourceId && edge.target_id === targetId) ||
          (edge.source_id === targetId && edge.target_id === sourceId)
        );
      })
    );
  };

  const canConnectAnyway = (compound) => {
    if (compound?.status !== "unconnected" || !compound.best_candidate) {
      return false;
    }
    if (compound.best_candidate.formal_charge !== compound.formal_charge) {
      return false;
    }
    if (compound.best_candidate.rejection_reasons?.includes("formal_charge_mismatch")) {
      return false;
    }
    if (existingEdgeBetween(compound.ligand_id, compound.best_candidate.ligand_id)) {
      return false;
    }
    if (compound.reason === "below_compatibility_threshold") {
      return true;
    }
    return Boolean(compound.best_candidate.rejection_reasons?.includes("below_compatibility_threshold"));
  };

  const syncProjectCompoundsMetadata = () => {
    if (!state.network) {
      return;
    }
    state.network.metadata = {
      ...(state.network.metadata || {}),
      project_compounds: state.network.nodes
        .filter((node) => node.is_project_compound)
        .map((node) => node.ligand_id)
        .sort(),
    };
  };

  const markAsProjectCompound = (nodeId) => {
    const node = state.network?.nodes?.find((item) => item.ligand_id === nodeId);
    if (!node || node.is_project_compound) {
      return;
    }
    node.is_project_compound = true;
    syncProjectCompoundsMetadata();
    render();
    setStatus(actionStatus, `${node.display_name || node.ligand_id} is now a project compound. Save the network to persist this change.`, "success");
  };

  const markExtensionCompoundConnected = (compound, edge) => {
    if (!state.extensionReport?.compounds?.[compound.ligand_id]) {
      return;
    }
    const entry = state.extensionReport.compounds[compound.ligand_id];
    if (entry.status === "unconnected") {
      state.extensionReport.summary = {
        ...(state.extensionReport.summary || {}),
        connected_compound_count: (state.extensionReport.summary?.connected_compound_count || 0) + 1,
        unconnected_compound_count: Math.max(
          0,
          (state.extensionReport.summary?.unconnected_compound_count || 0) - 1
        ),
      };
    }
    state.extensionReport.summary.new_edge_count = (state.extensionReport.summary?.new_edge_count || 0) + 1;
    state.extensionReport.new_edge_ids = [...new Set([...(state.extensionReport.new_edge_ids || []), edge.edge_id])];
    entry.status = "connected";
    entry.reason = "manual_override";
    entry.reason_label = reasonLabel("manual_override");
    entry.connected_existing_nodes = [
      ...new Set([...(entry.connected_existing_nodes || []), compound.best_candidate.ligand_id]),
    ].sort();
    entry.direct_existing_edges = [...new Set([...(entry.direct_existing_edges || []), edge.edge_id])];
    entry.new_edge_ids = [...new Set([...(entry.new_edge_ids || []), edge.edge_id])];
  };

  const connectCompoundAnyway = async (compound) => {
    if (!state.network || !canConnectAnyway(compound)) {
      return;
    }
    const targetId = compound.best_candidate.ligand_id;
    setStatus(actionStatus, `Creating manual edge ${compound.ligand_id} to ${targetId}...`);
    const payload = await request("/openfe-rbfe-septop/network/score-edge", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        network: state.network,
        source_id: compound.ligand_id,
        target_id: targetId,
      }),
    });
    state.network.edges.push(payload.edge);
    state.selectedEdgeId = payload.edge.edge_id;
    state.selectedNodeIds = [];
    markExtensionCompoundConnected(compound, payload.edge);
    render();
    setStatus(actionStatus, `Manual edge created between ${compound.ligand_id} and ${targetId}.`, "success");
  };

  const renderExtensionReport = () => {
    extensionBody.replaceChildren();
    if (!state.extensionReport) {
      extensionPanel.style.display = "none";
      return;
    }
    extensionPanel.style.display = "";
    const summary = state.extensionReport.summary || {};
    const summaryGrid = document.createElement("div");
    summaryGrid.style.display = "grid";
    summaryGrid.style.gridTemplateColumns = "repeat(auto-fit, minmax(110px, 1fr))";
    summaryGrid.style.gap = "0.45rem";
    [
      ["Added", summary.added_compound_count ?? 0],
      ["Connected", summary.connected_compound_count ?? 0],
      ["Unconnected", summary.unconnected_compound_count ?? 0],
      ["New edges", summary.new_edge_count ?? 0],
      ["Rejected candidates", summary.rejected_candidate_edge_count ?? 0],
    ].forEach(([label, value]) => {
      const item = document.createElement("div");
      item.style.border = "1px solid var(--border, #e2e8f0)";
      item.style.borderRadius = "0.45rem";
      item.style.padding = "0.45rem";
      item.appendChild(textNode("strong", String(value)));
      item.appendChild(textNode("div", label));
      summaryGrid.appendChild(item);
    });
    extensionBody.appendChild(summaryGrid);

    const thresholds = state.extensionReport.thresholds || {};
    const thresholdText = [
      `compatibility >= ${thresholds.compatibility_threshold ?? "n/a"}`,
      `assignment >= ${thresholds.project_assignment_threshold ?? "n/a"}`,
      `local cluster >= ${thresholds.local_cluster_threshold ?? "n/a"}`,
      `clash <= ${thresholds.max_clash_score ?? "n/a"}`,
    ].join(", ");
    const thresholdNode = textNode("div", thresholdText);
    thresholdNode.style.color = "var(--muted, #475569)";
    thresholdNode.style.fontSize = "0.85rem";
    extensionBody.appendChild(thresholdNode);

    const compounds = Object.values(state.extensionReport.compounds || {});
    if (!compounds.length) {
      extensionBody.appendChild(textNode("div", "No new compounds were added."));
      return;
    }
    compounds.forEach((compound) => {
      const details = document.createElement("details");
      details.open = compound.status === "unconnected";
      details.style.border = "1px solid var(--border, #e2e8f0)";
      details.style.borderRadius = "0.45rem";
      details.style.padding = "0.5rem";
      details.style.background =
        compound.status === "unconnected" ? "#fff7ed" : "var(--panel-soft, #f8fafc)";
      const title = document.createElement("summary");
      title.style.cursor = "pointer";
      title.style.fontWeight = "700";
      title.textContent = `${compound.display_name || compound.ligand_id}: ${compound.status}`;
      details.appendChild(title);
      const body = document.createElement("div");
      body.style.display = "grid";
      body.style.gap = "0.25rem";
      body.style.marginTop = "0.45rem";
      body.appendChild(textNode("div", compound.reason_label || reasonLabel(compound.reason)));
      if (compound.connected_existing_nodes?.length) {
        body.appendChild(
          textNode("div", `Connected existing nodes: ${compound.connected_existing_nodes.join(", ")}`)
        );
      }
      if (compound.best_candidate) {
        const best = compound.best_candidate;
        body.appendChild(
          textNode(
            "div",
            `Best candidate: ${best.display_name || best.ligand_id} (similarity ${best.similarity}, clash ${best.best_shared_protein_clash_score})`
          )
        );
        if (best.rejection_reasons?.length) {
          body.appendChild(textNode("div", `Candidate rejected: ${best.rejection_reasons.map(reasonLabel).join(", ")}`));
        }
      }
      if (canConnectAnyway(compound)) {
        const connectButton = makeButton(
          `Connect to ${compound.best_candidate.display_name || compound.best_candidate.ligand_id} anyway`
        );
        connectButton.style.width = "fit-content";
        connectButton.addEventListener("click", async (event) => {
          event.preventDefault();
          event.stopPropagation();
          try {
            connectButton.disabled = true;
            await connectCompoundAnyway(compound);
          } catch (error) {
            connectButton.disabled = false;
            setStatus(actionStatus, `Error: ${error.message || error}`, "error");
          }
        });
        body.appendChild(connectButton);
      }
      details.appendChild(body);
      extensionBody.appendChild(details);
    });
  };

  const updateSelectionPanel = () => {
    selectionBody.replaceChildren();
    if (state.selectedEdgeId) {
      const edge = state.network?.edges?.find((item) => item.edge_id === state.selectedEdgeId);
      if (!edge) {
        selectionBody.appendChild(textNode("div", "No selection."));
        return;
      }
      selectionBody.appendChild(textNode("strong", `Edge: ${edge.source_id} → ${edge.target_id}`));
      selectionBody.appendChild(textNode("div", `Type: ${edge.edge_kind}`));
      if (edge.result) {
        const result = document.createElement("div");
        result.style.display = "grid";
        result.style.gap = "0.2rem";
        result.appendChild(textNode("strong", "Result"));
        if (edge.result.label) {
          result.appendChild(textNode("div", edge.result.label));
        }
        if (edge.result.status) {
          result.appendChild(textNode("div", `status: ${edge.result.status}`));
        }
        selectionBody.appendChild(result);
      }
      const scores = document.createElement("div");
      scores.style.display = "grid";
      scores.style.gap = "0.2rem";
      Object.entries(edge.scores || {}).forEach(([key, value]) => {
        scores.appendChild(textNode("div", `${key}: ${value}`));
      });
      selectionBody.appendChild(scores);
      return;
    }
    if (state.selectedNodeIds.length) {
      state.selectedNodeIds.forEach((nodeId) => {
        const node = state.network?.nodes?.find((item) => item.ligand_id === nodeId);
        if (!node) return;
        const card = document.createElement("div");
      card.tabIndex = 0; card.setAttribute("role", "button"); card.setAttribute("aria-label", `Select ligand ${node.ligand_id}`);
      card.addEventListener("keydown", event => { if(event.key === "Enter" || event.key === " ") { event.preventDefault(); setSelection({nodeId:node.ligand_id, additive:event.ctrlKey || event.metaKey || state.selectedNodeIds.length === 1}); } });
        card.style.display = "grid";
        card.style.gap = "0.2rem";
        card.style.border = "1px solid var(--border, #e2e8f0)";
        card.style.borderRadius = "0.55rem";
        card.style.padding = "0.55rem";
        card.appendChild(textNode("strong", node.display_name || node.ligand_id));
        card.appendChild(textNode("div", `ID: ${node.ligand_id}`));
        card.appendChild(textNode("div", `Charge: ${node.formal_charge}`));
        card.appendChild(textNode("div", `Project: ${node.is_project_compound ? "yes" : "no"}`));
        if (!node.is_project_compound) {
          const projectButton = makeButton("Make Project Compound");
          projectButton.style.width = "fit-content";
          projectButton.addEventListener("click", (event) => {
            event.stopPropagation();
            markAsProjectCompound(node.ligand_id);
          });
          card.appendChild(projectButton);
        }
        const extensionItem = extensionItemForNode(node.ligand_id);
        if (extensionItem) {
          card.appendChild(
            textNode(
              "div",
              `Extension: ${extensionItem.status} - ${extensionItem.reason_label || reasonLabel(extensionItem.reason)}`
            )
          );
          if (extensionItem.best_candidate) {
            card.appendChild(
              textNode(
                "div",
                `Best candidate: ${extensionItem.best_candidate.display_name || extensionItem.best_candidate.ligand_id} (${extensionItem.best_candidate.similarity})`
              )
            );
          }
        }
        selectionBody.appendChild(card);
      });
      return;
    }
    selectionBody.appendChild(textNode("div", "No selection."));
  };

  const setSelection = ({ nodeId = null, edgeId = null, additive = false } = {}) => {
    if (edgeId) {
      state.selectedEdgeId = edgeId;
      state.selectedNodeIds = [];
      render();
      return;
    }
    if (nodeId) {
      state.selectedEdgeId = null;
      const next = additive ? [...state.selectedNodeIds] : [];
      const existingIndex = next.indexOf(nodeId);
      if (existingIndex >= 0) {
        next.splice(existingIndex, 1);
      } else {
        next.push(nodeId);
      }
      while (next.length > 2) {
        next.shift();
      }
      state.selectedNodeIds = next;
      render();
      return;
    }
    state.selectedEdgeId = null;
    state.selectedNodeIds = [];
    render();
  };

  const render = (saveChange = true) => {
    if (saveChange && state.network) {
      const next = JSON.stringify(state.network);
      if (signature !== next) {
        if (recordHistory && signature) {
          history.push(JSON.parse(signature)); history = history.slice(-50); future = [];
        }
        signature = next; options.onChange?.(state.network);
      }
      undoButton.disabled = !history.length; redoButton.disabled = !future.length;
    }
    applyTransform();
    visibleCards.clear();
    redrawLinks.clear();
    nodeLayer.replaceChildren();
    edgeLayer.replaceChildren();
    if (!state.network) {
      emptyState.style.display = "block";
      deleteEdgeButton.disabled = true;
      createEdgeButton.disabled = true;
      saveButton.disabled = true;
      arrangeButton.disabled = true;
      updateSelectionPanel();
      renderExtensionReport();
      return;
    }

    emptyState.style.display = "none";
    saveButton.disabled = false;
    arrangeButton.disabled = !state.network.nodes.length;
    createEdgeButton.disabled = state.selectedNodeIds.length !== 2;
    deleteEdgeButton.disabled = !state.selectedEdgeId;

    const nodesById = new Map(state.network.nodes.map((node) => [node.ligand_id, node]));
    const visibleNodes = state.network.nodes.filter(node => !options.filter || options.filter(node));
    const visibleIds = new Set(visibleNodes.map(node => node.ligand_id));

    if (options.directed) {
      const marker = document.createElementNS(edgeLayer.namespaceURI, "marker");
      for (const [name,value] of Object.entries({id:arrowId, viewBox:"0 0 10 10", refX:10, refY:5, markerWidth:4, markerHeight:4, orient:"auto"})) {
        marker.setAttribute(name,value);
      }
      const tip = document.createElementNS(edgeLayer.namespaceURI, "path");
      tip.setAttribute("d","M0 0L10 5 0 10Z");
      tip.setAttribute("fill","context-stroke");
      marker.append(tip);
      const defs = document.createElementNS(edgeLayer.namespaceURI, "defs");
      defs.append(marker);
      edgeLayer.append(defs);
    }
    const historical = new Map((state.network.edge_results || []).map(item => [item.edge_id, item]));
    state.network.edges.filter(edge => visibleIds.has(edge.source_id) && visibleIds.has(edge.target_id)).forEach((edge) => {
      const center = edgeCenter(edge, nodesById);
      if (!center) return;
      const group = document.createElementNS("http://www.w3.org/2000/svg", "g");
      const hitLine = document.createElementNS("http://www.w3.org/2000/svg", "line");
      hitLine.setAttribute("stroke", "transparent");
      hitLine.setAttribute("stroke-width", "18");
      hitLine.setAttribute("stroke-linecap", "round");
      hitLine.style.cursor = "pointer";
      group.appendChild(hitLine);

      const line = document.createElementNS("http://www.w3.org/2000/svg", "line");
      const selectedEdge = edge.edge_id === state.selectedEdgeId;
      const newExtensionEdge = isNewExtensionEdge(edge.edge_id);
      line.setAttribute("stroke", selectedEdge ? "#0f766e" : (newExtensionEdge ? "#2563eb" : "#94a3b8"));
      line.setAttribute("stroke-width", edge.edge_id === state.selectedEdgeId ? "5" : "3");
      line.setAttribute("stroke-linecap", "round");
      if (options.directed) line.setAttribute("marker-end", `url(#${arrowId})`);
      line.style.cursor = "pointer";
      if (workbench) {
        group.classList.add("rbfe-link");
        group.classList.toggle("selected", selectedEdge);
        group.classList.toggle("proposed", !!newExtensionEdge);
        group.classList.toggle("weak-mapping", options.directed && edge.score < state.network.minimum_score);
        group.classList.toggle("unreviewed-mapping", !edge.weak_accepted);
        hitLine.classList.add("rbfe-link-hit");
        line.classList.add("rbfe-link-line");
      }
      group.appendChild(line);

      const label = edge.label || `${edge.edge_kind} · sim=${edge.scores?.similarity ?? "n/a"}`;
      const text = document.createElementNS("http://www.w3.org/2000/svg", "text");
      text.setAttribute("text-anchor", "middle");
      text.setAttribute("font-size", "15");
      text.setAttribute("font-weight", "600");
      text.setAttribute("fill", selectedEdge ? "#0f766e" : (newExtensionEdge ? "#1d4ed8" : "#334155"));
      text.style.cursor = "pointer";
      const score = edge.score ?? edge.scores?.similarity;
      const recorded = historical.get(edge.edge_id);
      text.textContent = recorded?.ddg != null ? `${recorded.ddg.toFixed(2)} kcal/mol`
        : workbench && Number.isFinite(score) ? score.toFixed(2) : label;
      if (!workbench || selectedEdge || recorded?.ddg != null) group.appendChild(text);

      const onSelect = (event) => {
        event.stopPropagation();
        setSelection({ edgeId: edge.edge_id });
      };
      hitLine.addEventListener("click", onSelect);
      line.addEventListener("click", onSelect);
      text.addEventListener("click", onSelect);
      if (options.readOnly) group.style.pointerEvents = "none";
      if (workbench && !options.readOnly) {
        group.setAttribute("tabindex", "0");
        group.setAttribute("role", "button");
        const description = "Inspect " + center.source.display_name + " to " + center.target.display_name;
        group.setAttribute("aria-label", description);
        const tooltip = document.createElementNS(group.namespaceURI, "title");
        tooltip.textContent = description;
        group.appendChild(tooltip);
        group.dataset.edgeId = edge.edge_id;
        group.addEventListener("keydown", event => {
          if (event.key !== "Enter" && event.key !== " ") return;
          event.preventDefault();
          setSelection({edgeId: edge.edge_id});
          [...edgeLayer.children].find(element => element.dataset.edgeId === edge.edge_id)?.focus();
        });
      }
      const draw = () => {
        const { source, target, mx, my } = edgeCenter(edge, nodesById);
        const points = workbench ? cardLink(source, target) : {
          x1: source.layout_x, y1: source.layout_y, x2: target.layout_x, y2: target.layout_y,
        };
        group.style.display = points ? "" : "none";
        if (!points) return;
        for (const [name, value] of Object.entries(points)) {
          line.setAttribute(name, value);
          hitLine.setAttribute(name, value);
        }
        text.setAttribute("x", String(mx));
        text.setAttribute("y", String(my - 8));
      };
      if (workbench) {
        for (const id of [edge.source_id, edge.target_id]) {
          if (!redrawLinks.has(id)) redrawLinks.set(id, []);
          redrawLinks.get(id).push(draw);
        }
      }
      draw();
      edgeLayer.appendChild(group);
    });

    visibleNodes.forEach((node) => {
      const card = document.createElement("div");
      card.tabIndex = options.readOnly ? -1 : 0;
      card.setAttribute("role", options.readOnly ? "img" : "button");
      card.setAttribute("aria-label", options.inspect ? node.display_name : "Select ligand " + node.ligand_id);
      card.dataset.ligandId = node.ligand_id;
      card.addEventListener("keydown", event => {
        if (event.key !== "Enter" && event.key !== " ") return;
        event.preventDefault();
        setSelection({
          nodeId: node.ligand_id,
          additive: event.shiftKey || event.ctrlKey || event.metaKey || state.selectedNodeIds.length === 1,
        });
        [...nodeLayer.children].find(element => element.dataset.ligandId === node.ligand_id)?.focus();
      });
      card.style.position = "absolute";
      positionCard(card, node);
      card.style.transform = "translate(-50%, -50%)";
      const extensionItem = extensionItemForNode(node.ligand_id);
      const selected = state.selectedNodeIds.includes(node.ligand_id);
      if (workbench) {
        card.className = "rbfe-ligand-card";
        card.style.width = cardSize.width + "px";
        card.style.height = cardSize.height + "px";
        card.classList.toggle("selected", selected);
        card.classList.toggle("unconnected", extensionItem?.status === "unconnected");
        card.classList.toggle("proposed", !!extensionItem && extensionItem.status !== "unconnected");
        card.setAttribute("aria-pressed", selected);
        const heading = document.createElement("div");
        heading.className = "rbfe-ligand-heading";
        const title = textNode("strong", node.display_name || node.ligand_id);
        title.title = title.textContent;
        if (state.network.reference_id === node.ligand_id) {
          title.textContent += " · Ref";
          card.classList.add("rbfe-reference-card");
        }
        heading.append(title);
        if (Number.isFinite(node.formal_charge)) {
          const charge = textNode("span", node.formal_charge > 0 ? "+" + node.formal_charge : String(node.formal_charge));
          charge.title = "Formal charge " + charge.textContent;
          heading.append(charge);
        }
        const depiction = document.createElement("div");
        depiction.className = "rbfe-molecule-preview";
        if (node.svg) {
          const image = document.createElement("img");
          image.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(node.svg);
          image.alt = "";
          image.draggable = false;
          depiction.append(image);
        } else {
          depiction.textContent = "No depiction";
        }
        card.append(heading, depiction);
      } else {
        card.style.display = "inline-grid";
        card.style.width = "max-content";
        card.style.minWidth = "184px";
        card.style.maxWidth = "320px";
        card.style.background = extensionItem?.status === "unconnected" ? "#fff7ed" : "rgba(255,255,255,0.96)";
        let nodeBorder = "1px solid #cbd5e1";
        if (extensionItem?.status === "unconnected") {
          nodeBorder = "2px solid #b91c1c";
        } else if (extensionItem) {
          nodeBorder = "2px solid #2563eb";
        }
        if (state.selectedNodeIds.includes(node.ligand_id)) {
          nodeBorder = "2px solid #0f766e";
        }
        card.style.border = nodeBorder;
        card.style.borderRadius = "0.8rem";
        card.style.padding = "0.55rem";
        card.style.boxShadow = "0 10px 25px rgba(15, 23, 42, 0.08)";
        card.style.cursor = "move";
        card.style.userSelect = "none";
        card.style.pointerEvents = "auto";

        const title = textNode("div", node.display_name || node.ligand_id);
        title.style.fontWeight = "700";
        title.style.marginBottom = "0.35rem";
        const depiction = document.createElement("div");
        depiction.style.minHeight = "0";
        depiction.style.display = "grid";
        depiction.style.placeItems = "center";
        depiction.style.borderRadius = "0.55rem";
        depiction.style.background = "var(--panel-soft, #f8fafc)";
        depiction.style.padding = "0.3rem";
        depiction.style.width = "max-content";
        depiction.style.maxWidth = "100%";
        depiction.innerHTML = node.svg || "<div style='color:#64748b'>No depiction</div>";
        const depictionSvg = depiction.querySelector("svg");
        if (depictionSvg) {
          depictionSvg.style.display = "block";
          depictionSvg.style.overflow = "visible";
          depictionSvg.style.maxWidth = "100%";
          depictionSvg.style.height = "auto";
        }

        const meta = document.createElement("div");
        meta.style.display = "grid";
        meta.style.gap = "0.16rem";
        meta.style.fontSize = "0.8rem";
        meta.style.marginTop = "0.35rem";
        meta.appendChild(textNode("div", `ID: ${node.ligand_id}`));
        meta.appendChild(textNode("div", `Charge: ${node.formal_charge}`));
        meta.appendChild(textNode("div", `${node.is_project_compound ? "Project compound" : "Regular ligand"}`));
        if (extensionItem) {
          const badge = textNode(
            "div",
            extensionItem.status === "unconnected" ? "New: not connected" : "New: connected"
          );
          badge.style.marginTop = "0.2rem";
          badge.style.fontWeight = "700";
          badge.style.color = extensionItem.status === "unconnected" ? "#b91c1c" : "#0f766e";
          meta.appendChild(badge);
        }

        card.appendChild(title);
        card.appendChild(depiction);
        card.appendChild(meta);
      }

      card.addEventListener("pointerdown", (event) => {
        if (event.button !== 0 || interaction) return;
        event.stopPropagation();
        interaction = {
          type: "drag-node",
          node,
          pointerId: event.pointerId,
          startX: event.clientX,
          startY: event.clientY,
          originX: Number(node.layout_x),
          originY: Number(node.layout_y),
        };
        viewport.style.cursor = "grabbing";
      });
      card.addEventListener("click", (event) => {
        event.stopPropagation();
        setSelection({
          nodeId: node.ligand_id,
          additive: event.metaKey || event.ctrlKey || state.selectedNodeIds.length === 1,
        });
      });

      if (options.readOnly) card.style.pointerEvents = "none";
      if (workbench) visibleCards.set(node.ligand_id, card);
      nodeLayer.appendChild(card);
    });

    if (saveChange) {
      updateSelectionPanel();
      options.onSelect?.(state.selectedNodeIds, state.selectedEdgeId);
      renderExtensionReport();
      summaryBody.textContent = buildSummaryText(state.network);
    }
  };

  viewport.addEventListener("pointerdown", (event) => {
    if (
      event.target !== viewport &&
      event.target !== scene &&
      event.target !== edgeLayer &&
      event.target !== nodeLayer
    ) {
      return;
    }
    if (event.button !== 0 || interaction) return;
    interaction = {
      type: "pan",
      pointerId: event.pointerId,
      startX: event.clientX,
      startY: event.clientY,
      originX: state.panX,
      originY: state.panY,
    };
    viewport.style.cursor = "grabbing";
    setSelection();
  });

  viewport.addEventListener("wheel", (event) => {
    event.preventDefault();
    const bounds = viewport.getBoundingClientRect();
    zoomAt(event.deltaY < 0 ? 1.1 : 0.9, event.clientX - bounds.left, event.clientY - bounds.top);
  });

  document.addEventListener("pointermove", (event) => {
    if (interaction?.pointerId !== event.pointerId || !state.network) return;
    const dx = event.clientX - interaction.startX, dy = event.clientY - interaction.startY;
    if (interaction.type === "pan") {
      state.fitted = false;
      state.panX = interaction.originX + dx;
      state.panY = interaction.originY + dy;
      applyTransform();
      return;
    }
    if (!interaction.moved) {
      if (Math.hypot(dx, dy) < 4) return;
      interaction.moved = true;
      viewport.setPointerCapture(event.pointerId);
    }
    const { node, originX, originY } = interaction;
    moveCard(node, originX + dx / state.zoom, originY + dy / state.zoom);
    if (workbench) {
      const card = visibleCards.get(node.ligand_id);
      if (card) {
        card.style.zIndex = "1";
        positionCard(card, node);
      }
      redrawLinks.get(node.ligand_id)?.forEach(draw => draw());
    } else render(false);
  }, { signal: controller.signal });

  const endInteraction = (event) => {
    if (interaction?.pointerId !== event.pointerId) return;
    const { type, moved, node } = interaction;
    interaction = null;
    viewport.style.cursor = "grab";
    if (type !== "drag-node" || !moved) return;
    if (workbench) {
      const peers = state.network.nodes.filter(other => other !== node);
      const { layout_x, layout_y } = nearestOpenPosition(node, peers);
      moveCard(node, layout_x, layout_y);
    }
    render();
  };
  document.addEventListener("pointerup", endInteraction, { signal: controller.signal });
  document.addEventListener("pointercancel", endInteraction, { signal: controller.signal });

  function zoomAt(factor, x = viewport.clientWidth / 2, y = viewport.clientHeight / 2) {
    const nextZoom = Math.max(0.02, Math.min(2.5, state.zoom * factor));
    const ratio = nextZoom / state.zoom;
    state.panX = x - (x - state.panX) * ratio;
    state.panY = y - (y - state.panY) * ratio;
    state.zoom = nextZoom;
    state.fitted = false;
    applyTransform();
  }
  zoomInButton.onclick = () => zoomAt(1.1);
  zoomOutButton.onclick = () => zoomAt(0.9);

  function fitNetwork() {
    const visible = state.network?.nodes.filter(node => !options.filter || options.filter(node));
    if (!visible?.length || !viewport.clientWidth || !viewport.clientHeight) return;
    const xs = visible.map(n => Number(n.layout_x)), ys = visible.map(n => Number(n.layout_y));
    const padX = workbench ? cardSize.width / 2 + 36 : 170;
    const padY = workbench ? cardSize.height / 2 + 36 : 120;
    const minX = Math.min(...xs) - padX, maxX = Math.max(...xs) + padX;
    const minY = Math.min(...ys) - padY, maxY = Math.max(...ys) + padY;
    state.zoom = Math.min(1.5, viewport.clientWidth / (maxX - minX), viewport.clientHeight / (maxY - minY));
    state.panX = (viewport.clientWidth - (maxX - minX) * state.zoom) / 2 - minX * state.zoom;
    state.panY = (viewport.clientHeight - (maxY - minY) * state.zoom) / 2 - minY * state.zoom;
    state.fitted = true;
    applyTransform();
  }
  fitButton.onclick = fitNetwork;
  arrangeButton.onclick = () => {
    arrange(state.network, true);
    render();
    fitNetwork();
  };
  undoButton.onclick = () => { if(!history.length) return; future.push(JSON.parse(signature)); state.network=history.pop(); recordHistory=false; render(); recordHistory=true; };
  redoButton.onclick = () => { if(!future.length) return; history.push(JSON.parse(signature)); state.network=future.pop(); recordHistory=false; render(); recordHistory=true; };

  createEdgeButton.onclick = async () => {
    try {
      if (!state.network || state.selectedNodeIds.length !== 2) {
        throw new Error("Select exactly two ligand nodes.");
      }
      setStatus(actionStatus, "Calculating edge scores...");
      const payload = await request("/openfe-rbfe-septop/network/score-edge", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          network: state.network,
          source_id: state.selectedNodeIds[0],
          target_id: state.selectedNodeIds[1],
        }),
      });
      if (options.chooseMapping) {
        options.chooseMapping(payload);
        return;
      }
      state.network.edges.push(payload.edge);
      state.selectedEdgeId = payload.edge.edge_id;
      state.selectedNodeIds = [];
      render();
      setStatus(actionStatus, "Edge created and scored.", "success");
    } catch (error) {
      setStatus(actionStatus, `Error: ${error.message || error}`, "error");
    }
  };

  deleteEdgeButton.onclick = () => {
    if (!state.network || !state.selectedEdgeId) {
      return;
    }
    state.network.edges = state.network.edges.filter((edge) => edge.edge_id !== state.selectedEdgeId);
    state.selectedEdgeId = null;
    render();
    setStatus(actionStatus, "Edge removed from the current network.", "success");
  };

  saveButton.onclick = async () => {
    try {
      if (!state.network) {
        throw new Error("No network is loaded.");
      }
      setStatus(actionStatus, "Saving network...");
      const payload = await request("/openfe-rbfe-septop/network/save", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          network: state.network,
          saved_path: state.savedPath,
          target_path: savePathInput.value || state.savedPath || "",
          edge_records_path: state.edgeRecordsPath || "",
        }),
      });
      setNetwork(payload);
      setStatus(actionStatus, `Network saved to ${payload.saved_path}`, "success");
    } catch (error) {
      setStatus(actionStatus, `Error: ${error.message || error}`, "error");
    }
  };

  if (workbench) {
    saveButton.remove(); savePathInput.remove();
    if (options.chooseMapping) createEdgeButton.remove();
    root.className = "rbfe-canvas-editor";
    root.style.removeProperty("display");
    root.style.removeProperty("gap");
    toolbar.className = "rbfe-canvas-toolbar";
    toolbar.insertBefore(layoutMode, deleteEdgeButton);
    toolbar.insertBefore(arrangeButton, deleteEdgeButton);
    fullscreenButton.className = "rbfe-fullscreen-toggle";
    toolbar.append(fullscreenButton);
    if (options.readOnly) {
      for (const control of [createEdgeButton, deleteEdgeButton, undoButton, redoButton, layoutMode, arrangeButton]) control.remove();
    }
    viewport.className = "rbfe-network-canvas";
    viewport.style.removeProperty("height");
    viewport.style.touchAction = "none";
    detailsGrid.className = "rbfe-network-details"; detailsGrid.style.display = "block";
    const layout = document.createElement("div"); layout.className = "rbfe-network-layout";
    if (options.inspect) detailsGrid.replaceChildren(options.inspect);
    if (options.readOnly) {
      layout.classList.add("rbfe-read-only-layout");
      layout.append(viewport);
    } else layout.append(viewport, detailsGrid);
    root.replaceChildren(toolbar, actionStatus, layout);
    emptyState.textContent = "Build from selected inputs or load a network to begin.";
    const workspace = options.fullscreenTarget || root;
    workspace.classList.add("rbfe-workspace");
    stopFullscreen = connectFullscreen(workspace, fullscreenButton, controller.signal);
    let width, height;
    resizeObserver = new ResizeObserver(() => {
      const nextWidth = viewport.clientWidth, nextHeight = viewport.clientHeight;
      if (!nextWidth || !nextHeight) return;
      if (state.fitted) fitNetwork();
      else if (width && height) {
        state.panX += (nextWidth - width) / 2;
        state.panY += (nextHeight - height) / 2;
        applyTransform();
      }
      width = nextWidth;
      height = nextHeight;
    });
    resizeObserver.observe(viewport);
  }
  render();

  return {
    dispose() {
      controller.abort();
      stopFullscreen?.();
      resizeObserver?.disconnect();
      root.replaceChildren();
    },
    root,
    setNetwork,
    getNetwork,
    clearNetwork() {
      history = []; future = []; signature = "";
      state.network = null;
      state.selectedNodeIds = [];
      state.selectedEdgeId = null;
      render();
    },
    refresh() { render(); if (state.fitted) fitNetwork(); },
    updateNetwork(next) {
      state.network = next;
      if (workbench) arrange(next);
      else enforceMinimumNodeSpacing(next);
      render();
      if (state.fitted) fitNetwork();
    },
    getSavedPath,
    getManifestPath,
    getEdgeRecordsPath,
    setStatus(message, tone = "info") {
      setStatus(actionStatus, message, tone);
    },
  };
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
