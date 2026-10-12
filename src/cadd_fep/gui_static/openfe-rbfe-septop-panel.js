import {
  backendSection,
  checkbox,
  field,
  input,
  modeSwitchSection,
  numberInput,
  row,
  section,
  sectionNote,
  stepSection,
  submitBar,
  textarea,
  toolHero,
} from "../../assets/plugin_uikit.js";
import {
  buildCanvasEditor,
  createComplexesInputPanel,
  createExistingFilePanel,
  createExistingJsonPanel,
  createSharedInputPanel,
  fetchJson,
  parseJsonObject,
} from "./rbfe-network.js";

const createTextInput = (type = "text", placeholder = "") => input(type, placeholder);
const createCheckbox = (checked = false) => checkbox(checked);

const extensionStatusMessage = (report) => {
  const summary = report?.summary;
  if (!summary) {
    return "Network extended. Review the new edges and save when ready.";
  }
  return [
    `Network extended: ${summary.added_compound_count ?? 0} added`,
    `${summary.connected_compound_count ?? 0} connected`,
    `${summary.unconnected_compound_count ?? 0} unconnected`,
    `${summary.new_edge_count ?? 0} new edges`,
  ].join(", ");
};

const buildSeptopSimulationStep = () => {
  const step = stepSection(
    3,
    "Simulation Settings",
    "Configure the SepTop preparation and protocol parameters."
  );

  const operationMode = document.createElement("select");
  [
    { value: "plan", label: "plan" },
    { value: "prepare", label: "prepare" },
    { value: "run", label: "run" },
  ].forEach((optionMeta) => {
    const option = document.createElement("option");
    option.value = optionMeta.value;
    option.textContent = optionMeta.label;
    operationMode.appendChild(option);
  });
  operationMode.value = "run";

  const protocolRepeats = numberInput("");
  protocolRepeats.placeholder = "optional";
  const settingsOverrides = textarea('{ "engine_settings.compute_platform": "CUDA" }');
  settingsOverrides.rows = 4;
  settingsOverrides.style.resize = "vertical";
  settingsOverrides.style.background = "var(--input-bg, #ffffff)";
  settingsOverrides.style.color = "var(--ink, #0f172a)";
  settingsOverrides.style.borderColor = "var(--border, #e2e8f0)";

  const settingsContainer = document.createElement("div");
  settingsContainer.style.display = "grid";
  settingsContainer.style.gap = "0.6rem";
  settingsContainer.style.border = "1px solid var(--border, #e2e8f0)";
  settingsContainer.style.borderRadius = "0.6rem";
  settingsContainer.style.padding = "0.8rem";
  settingsContainer.style.width = "100%";
  const settingsHeader = document.createElement("div");
  settingsHeader.style.fontWeight = "600";
  settingsHeader.style.display = "flex";
  settingsHeader.style.alignItems = "center";
  settingsHeader.style.justifyContent = "space-between";
  settingsHeader.style.cursor = "pointer";
  const settingsTitle = document.createElement("span");
  settingsTitle.textContent = "Advanced protocol settings";
  settingsHeader.appendChild(settingsTitle);
  const settingsToggle = document.createElement("span");
  settingsToggle.textContent = "Show";
  settingsToggle.style.fontSize = "0.8rem";
  settingsToggle.style.color = "var(--tab-active-ink, #0f766e)";
  settingsHeader.appendChild(settingsToggle);
  const settingsNote = document.createElement("div");
  settingsNote.textContent = "Edit values below to create settings_overrides.";
  settingsNote.style.color = "var(--muted, #64748b)";
  const settingsFilter = createTextInput("text", "Filter settings...");
  settingsFilter.style.maxWidth = "320px";
  const settingsTable = document.createElement("div");
  settingsTable.style.display = "grid";
  settingsTable.style.gridTemplateColumns = "2fr 1.5fr 1.5fr";
  settingsTable.style.gap = "0.5rem";
  const settingsRows = document.createElement("div");
  settingsRows.style.display = "grid";
  settingsRows.style.gap = "0.4rem";
  settingsRows.style.marginTop = "0.5rem";
  settingsRows.style.minHeight = "120px";
  settingsRows.style.background = "var(--panel-soft, #f8fafc)";
  settingsRows.style.border = "1px solid var(--border, #e2e8f0)";
  settingsRows.style.borderRadius = "0.6rem";
  settingsRows.style.padding = "0.6rem";
  settingsRows.style.overflow = "auto";
  settingsRows.style.maxHeight = "360px";
  settingsContainer.appendChild(settingsHeader);
  settingsContainer.appendChild(settingsNote);
  settingsContainer.appendChild(settingsFilter);
  settingsContainer.appendChild(settingsTable);
  settingsContainer.appendChild(settingsRows);
  const settingsPanel = [settingsNote, settingsFilter, settingsTable, settingsRows];
  settingsPanel.forEach((node) => {
    node.style.display = "none";
  });
  settingsHeader.onclick = () => {
    const isHidden = settingsPanel[0].style.display === "none";
    settingsPanel.forEach((node) => {
      node.style.display = isHidden ? "block" : "none";
    });
    settingsToggle.textContent = isHidden ? "Hide" : "Show";
  };

  const overrides = new Map();
  const overridesRaw = new Map();

  const flattenSettings = (obj, prefix = "") => {
    const rows = [];
    Object.entries(obj || {}).forEach(([key, value]) => {
      const path = prefix ? `${prefix}.${key}` : key;
      if (value && typeof value === "object" && !Array.isArray(value)) {
        if ("val" in value && "unit" in value && Object.keys(value).length === 2) {
          rows.push({ path, value, kind: "unit" });
        } else {
          rows.push(...flattenSettings(value, path));
        }
      } else {
        rows.push({ path, value, kind: Array.isArray(value) ? "array" : typeof value });
      }
    });
    return rows;
  };

  const parseOverrideValue = (raw, kind, defaultValue) => {
    const trimmed = raw.trim();
    if (!trimmed) return null;
    if (kind === "unit" && typeof defaultValue === "object" && defaultValue?.unit) {
      if (/^-?\d+(\.\d+)?([eE][+-]?\d+)?$/.test(trimmed)) {
        return `${trimmed} ${defaultValue.unit}`;
      }
    }
    if (/^-?\d+(\.\d+)?([eE][+-]?\d+)?$/.test(trimmed)) {
      return Number(trimmed);
    }
    try {
      return JSON.parse(trimmed);
    } catch {
      if (trimmed.startsWith("[") && trimmed.endsWith("]")) {
        const normalized = trimmed
          .replace(/'/g, '"')
          .replace(/\bTrue\b/g, "true")
          .replace(/\bFalse\b/g, "false")
          .replace(/\bNone\b/g, "null");
        try {
          return JSON.parse(normalized);
        } catch {
          return raw;
        }
      }
      return raw;
    }
  };

  const renderSettings = (rows) => {
    if (!rows.length) {
      const empty = document.createElement("div");
      empty.textContent = "No settings found.";
      empty.style.color = "var(--muted, #64748b)";
      settingsRows.replaceChildren(empty);
      return;
    }
    settingsTable.replaceChildren(
      document.createElement("strong"),
      document.createElement("strong"),
      document.createElement("strong")
    );
    settingsTable.children[0].textContent = "Setting";
    settingsTable.children[1].textContent = "Default";
    settingsTable.children[2].textContent = "Override";
    settingsRows.replaceChildren(
      ...rows.map((rowMeta) => {
        const line = document.createElement("div");
        line.style.display = "grid";
        line.style.gridTemplateColumns = "2fr 1.5fr 1.5fr";
        line.style.gap = "0.5rem";
        line.style.alignItems = "center";
        const label = document.createElement("div");
        label.textContent = rowMeta.path;
        label.style.fontSize = "0.85rem";
        const def = document.createElement("div");
        def.textContent =
          rowMeta.kind === "unit"
            ? `${rowMeta.value.val} ${rowMeta.value.unit}`
            : JSON.stringify(rowMeta.value);
        def.style.color = "var(--muted, #64748b)";
        def.style.fontSize = "0.8rem";

        let overrideInput;
        if (rowMeta.kind === "boolean") {
          const current = overrides.has(rowMeta.path)
            ? Boolean(overrides.get(rowMeta.path))
            : Boolean(rowMeta.value);
          overrideInput = createCheckbox(current);
          overrideInput.onchange = () => {
            if (overrideInput.checked === Boolean(rowMeta.value)) {
              overrides.delete(rowMeta.path);
              overridesRaw.delete(rowMeta.path);
            } else {
              overrides.set(rowMeta.path, overrideInput.checked);
              overridesRaw.set(rowMeta.path, String(overrideInput.checked));
            }
          };
        } else {
          overrideInput = createTextInput("text", "");
          overrideInput.placeholder = "Override";
          overrideInput.value = overridesRaw.get(rowMeta.path) || "";
          overrideInput.oninput = () => {
            overridesRaw.set(rowMeta.path, overrideInput.value);
            if (!overrideInput.value.trim()) {
              overrides.delete(rowMeta.path);
              overridesRaw.delete(rowMeta.path);
              return;
            }
            const parsed = parseOverrideValue(
              overrideInput.value,
              rowMeta.kind,
              rowMeta.value
            );
            overrides.set(rowMeta.path, parsed === null ? overrideInput.value : parsed);
          };
        }

        line.appendChild(label);
        line.appendChild(def);
        line.appendChild(overrideInput);
        return line;
      })
    );
  };

  const loadSettings = async () => {
    try {
      const loading = document.createElement("div");
      loading.textContent = "Loading settings...";
      loading.style.color = "var(--muted, #64748b)";
      settingsRows.replaceChildren(loading);
      const payload = await fetchJson("/openfe-rbfe-septop/settings");
      if (!payload || !payload.settings) {
        throw new Error("No settings returned");
      }
      const rows = flattenSettings(payload.settings);
      settingsTitle.textContent = `Advanced protocol settings (${rows.length})`;
      renderSettings(rows);
      settingsFilter.oninput = () => {
        const query = settingsFilter.value.toLowerCase();
        const filtered = rows.filter((rowMeta) => rowMeta.path.toLowerCase().includes(query));
        renderSettings(filtered);
      };
    } catch (error) {
      const err = document.createElement("div");
      err.textContent = `Unable to load settings: ${error.message || error}`;
      err.style.color = "var(--danger-dark, #b91c1c)";
      settingsRows.replaceChildren(err);
    }
  };

  step.body.appendChild(
    row([
      field("Operation mode", operationMode),
      field("Protocol repeats", protocolRepeats, {
        tip: "Optional SepTop protocol repeats override.",
      }),
    ])
  );
  step.body.appendChild(settingsContainer);
  step.body.appendChild(
    field("Additional overrides", settingsOverrides, {
      tip: "Optional JSON object merged into SepTop protocol settings.",
    })
  );

  loadSettings();

  return {
    panel: step.panel,
    operationMode,
    protocolRepeats,
    settingsOverrides,
    collectOverrides() {
      const overridesObj = {};
      overrides.forEach((value, key) => {
        overridesObj[key] = value;
      });
      return overridesObj;
    },
  };
};

const buildOpenfeRbfeSeptopPanel = () => {
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";
  container.appendChild(
    toolHero(
      "OpenFE RBFE SepTop",
      "Plan, edit, save, and submit separate-topology RBFE ligand networks."
    )
  );

  const inputStep = stepSection(
    1,
    "Input Structures",
    "Choose one input mode, then generate or load the ligand network."
  );
  const inputModes = modeSwitchSection({
    label: "Input mode",
    modes: [
      { value: "shared", label: "Protein + ligands" },
      { value: "complexes", label: "Multiple complexes" },
      { value: "existing_network", label: "Existing network" },
      { value: "existing_bundle", label: "Existing bundle" },
      { value: "existing_transformations", label: "Existing transformations" },
    ],
    defaultMode: "shared",
  });
  const sharedPanel = createSharedInputPanel();
  const complexesPanel = createComplexesInputPanel();
  const existingNetworkPanel = createExistingJsonPanel({
    label: "Ligand network JSON",
    pathPlaceholder: "/path/on/server/ligand_network.json",
    fileField: "existing_network_file",
    pathField: "existing_network_path",
    note: "Load an existing saved ligand network into the editor.",
    inputMode: "existing_network",
  });
  const existingBundlePanel = createExistingFilePanel({
    accept: ".zip",
    label: "Ligand network bundle ZIP",
    pathPlaceholder: "/path/on/server/ligand_network_bundle.zip",
    fileField: "existing_network_bundle_file",
    pathField: "existing_network_bundle_path",
    note: "Load a portable ligand network bundle and keep reusable completed edge records available for submission.",
    inputMode: "existing_bundle",
  });
  const existingManifestPanel = createExistingJsonPanel({
    label: "Transformations manifest JSON",
    pathPlaceholder: "/path/on/server/transformations_manifest.json",
    fileField: "existing_transformations_manifest_file",
    pathField: "existing_transformations_manifest_path",
    note: "Use this when you want to submit already prepared transformations without editing a network.",
    inputMode: "existing_transformations",
  });
  inputModes.addModePanel("shared", sharedPanel.panel);
  inputModes.addModePanel("complexes", complexesPanel.panel);
  inputModes.addModePanel("existing_network", existingNetworkPanel.panel);
  inputModes.addModePanel("existing_bundle", existingBundlePanel.panel);
  inputModes.addModePanel("existing_transformations", existingManifestPanel.panel);
  inputModes.setMode("shared");
  inputStep.body.appendChild(inputModes.root);

  const buildAction = submitBar("Generate / Load Network");
  inputStep.body.appendChild(buildAction.container);
  container.appendChild(inputStep.panel);

  const editorStep = stepSection(
    2,
    "Ligand Network",
    "Inspect the generated graph, drag ligands, add or remove edges, then save the edited network."
  );
  const canvas = buildCanvasEditor();
  editorStep.body.appendChild(canvas.root);

  const extendSection = section("Add Compounds");
  extendSection.appendChild(
    sectionNote(
      "Add new compounds to the current network using the same fixed-edge extension semantics as the backend planner."
    )
  );
  const extendModes = modeSwitchSection({
    label: "Extension mode",
    modes: [
      { value: "shared", label: "Protein + ligands" },
      { value: "complexes", label: "Multiple complexes" },
    ],
    defaultMode: "shared",
  });
  const extendSharedPanel = createSharedInputPanel();
  const extendComplexesPanel = createComplexesInputPanel();
  extendModes.addModePanel("shared", extendSharedPanel.panel);
  extendModes.addModePanel("complexes", extendComplexesPanel.panel);
  extendModes.setMode("shared");
  extendSection.appendChild(extendModes.root);
  const extendAction = submitBar("Add Compounds");
  extendSection.appendChild(extendAction.container);
  editorStep.body.appendChild(extendSection);
  container.appendChild(editorStep.panel);

  const simulationStep = buildSeptopSimulationStep();
  container.appendChild(simulationStep.panel);

  const submissionRuntime = backendSection();
  submissionRuntime.setBackends(["local", "slurm"], "local");
  const runtimeHeading = submissionRuntime.panel.querySelector("h3");
  if (runtimeHeading) {
    runtimeHeading.textContent = "Step 4 - Runtime / Backend";
  }

  const submitAction = submitBar("Submit SepTop Job");
  container.appendChild(submissionRuntime.panel);
  container.appendChild(submitAction.container);

  const activeInputController = () => {
    if (inputModes.getMode() === "shared") return sharedPanel;
    if (inputModes.getMode() === "complexes") return complexesPanel;
    if (inputModes.getMode() === "existing_network") return existingNetworkPanel;
    if (inputModes.getMode() === "existing_bundle") return existingBundlePanel;
    return existingManifestPanel;
  };

  const activeExtensionController = () =>
    (extendModes.getMode() === "shared" ? extendSharedPanel : extendComplexesPanel);

  buildAction.button.onclick = async () => {
    try {
      const controller = activeInputController();
      if (!controller.isValid()) {
        throw new Error("Complete the selected input section first.");
      }
      buildAction.setBusy(true);
      buildAction.setStatus("Preparing network...");
      const formData = new FormData();
      controller.appendToFormData(formData);
      const payload = await fetchJson("/openfe-rbfe-septop/network/build", {
        method: "POST",
        body: formData,
      });
      canvas.setNetwork(payload);
      if (payload.network) {
        buildAction.setStatus("Ligand network loaded.", "success");
        canvas.setStatus("Ligand network ready for editing.", "success");
      } else {
        buildAction.setStatus("Prepared transformations manifest loaded.", "success");
        canvas.setStatus(
          "No editable network is available for a manifest-only submission. You can still submit in Step 4.",
          "info"
        );
      }
    } catch (error) {
      buildAction.setStatus(`Error: ${error.message || error}`, "error");
      canvas.setStatus(`Error: ${error.message || error}`, "error");
    } finally {
      buildAction.setBusy(false);
    }
  };

  extendAction.button.onclick = async () => {
    try {
      const network = canvas.getNetwork();
      if (!network) {
        throw new Error("Load or generate a network before adding compounds.");
      }
      const controller = activeExtensionController();
      if (!controller.isValid()) {
        throw new Error("Complete the selected extension inputs first.");
      }
      extendAction.setBusy(true);
      extendAction.setStatus("Extending network...");
      const formData = new FormData();
      controller.appendToFormData(formData);
      formData.append("network_json", JSON.stringify(network));
      if (canvas.getSavedPath()) {
        formData.append("saved_path", canvas.getSavedPath());
      }
      if (canvas.getEdgeRecordsPath()) {
        formData.append("edge_records_path", canvas.getEdgeRecordsPath());
      }
      const payload = await fetchJson("/openfe-rbfe-septop/network/extend", {
        method: "POST",
        body: formData,
      });
      canvas.setNetwork(payload);
      const statusMessage = extensionStatusMessage(payload.extension_report);
      extendAction.setStatus(statusMessage, "success");
      canvas.setStatus(statusMessage, "success");
    } catch (error) {
      extendAction.setStatus(`Error: ${error.message || error}`, "error");
      canvas.setStatus(`Error: ${error.message || error}`, "error");
    } finally {
      extendAction.setBusy(false);
    }
  };

  submitAction.button.onclick = async () => {
    try {
      submitAction.setBusy(true);
      submitAction.setStatus("Submitting job...");
      const network = canvas.getNetwork();
      const manifestPath = canvas.getManifestPath();
      if (!network && !manifestPath) {
        throw new Error("Generate/load a network or load an existing transformations manifest first.");
      }
      parseJsonObject(simulationStep.settingsOverrides.value, "Settings overrides");
      const advancedOverrides = simulationStep.collectOverrides();

      const formData = new FormData();
      formData.append("operation_mode", simulationStep.operationMode.value || "run");
      formData.append("backend", submissionRuntime.backendSelect.value || "local");
      formData.append("job_name", submissionRuntime.jobName.value || "");
      if (network) {
        formData.append("network_json", JSON.stringify(network));
        if (canvas.getSavedPath()) {
          formData.append("saved_path", canvas.getSavedPath());
        }
        if (canvas.getEdgeRecordsPath()) {
          formData.append("edge_records_path", canvas.getEdgeRecordsPath());
        }
      } else if (manifestPath) {
        formData.append("existing_transformations_manifest_path", manifestPath);
      }
      if (simulationStep.protocolRepeats.value) {
        formData.append(
          "protocol_repeats",
          String(Number(simulationStep.protocolRepeats.value))
        );
      }
      const extraOverrides = parseJsonObject(
        simulationStep.settingsOverrides.value,
        "Settings overrides"
      );
      formData.append(
        "settings_overrides",
        JSON.stringify({ ...advancedOverrides, ...extraOverrides })
      );

      if (submissionRuntime.backendSelect.value === "slurm") {
        if (submissionRuntime.slurm.partition.value) {
          formData.append("slurm_partition", submissionRuntime.slurm.partition.value);
        }
        if (submissionRuntime.slurm.time.value) {
          formData.append("slurm_time", submissionRuntime.slurm.time.value);
        }
        if (submissionRuntime.slurm.account.value) {
          formData.append("slurm_account", submissionRuntime.slurm.account.value);
        }
        if (submissionRuntime.slurm.sbatchOptions.value) {
          formData.append("sbatch_options", submissionRuntime.slurm.sbatchOptions.value);
        }
        submissionRuntime.slurm.envPackFile.appendToFormData(
          formData,
          "slurm_env_pack_file",
          "slurm_env_pack_path"
        );
        submissionRuntime.slurm.wheelhouseFile.appendToFormData(
          formData,
          "slurm_wheelhouse_file",
          "slurm_wheelhouse_path"
        );
        submissionRuntime.slurm.requirementsFile.appendToFormData(
          formData,
          "slurm_requirements_file",
          "slurm_requirements_path"
        );
      }

      const payload = await fetchJson("/openfe-rbfe-septop/run-upload", {
        method: "POST",
        body: formData,
      });
      submitAction.setStatus(`Job submitted: ${payload.job_id}`, "success");
    } catch (error) {
      submitAction.setStatus(`Error: ${error.message || error}`, "error");
    } finally {
      submitAction.setBusy(false);
    }
  };

  return container;
};

export { buildOpenfeRbfeSeptopPanel };
