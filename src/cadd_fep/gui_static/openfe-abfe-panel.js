import {
  backendSection,
  checkbox,
  createFilePicker,
  field,
  formatJobOptionLabel,
  input,
  numberInput,
  row,
  section,
  submitBar,
  textarea,
  toolHero,
} from "../../assets/plugin_uikit.js";

const buildFormField = (label, control, tooltip = "") =>
  field(label, control, { tip: tooltip });

const node = (tag, text = "") => {
  const el = document.createElement(tag);
  if (text) {
    el.textContent = text;
  }
  return el;
};

const createInput = (type, placeholder = "") => input(type, placeholder);

const createNumberInput = (_placeholder, value = "") => {
  const input = numberInput("");
  if (value !== "") {
    input.value = String(value);
  }
  return input;
};

const createCheckbox = (checked = false) => checkbox(checked);

const createTextarea = (placeholder) => {
  const area = textarea(placeholder);
  area.rows = 4;
  area.style.resize = "vertical";
  area.style.background = "var(--input-bg, #ffffff)";
  area.style.color = "var(--ink, #0f172a)";
  area.style.borderColor = "var(--border, #e2e8f0)";
  return area;
};

const parseJson = (text) => {
  if (!text.trim()) return {};
  try {
    return JSON.parse(text);
  } catch (err) {
    throw new Error("settings_overrides must be valid JSON");
  }
};

const buildOpenfeForm = () => {
  const form = document.createElement("div");
  form.style.display = "grid";
  form.style.gap = "1rem";
  form.style.maxWidth = "none";
  form.style.width = "100%";

  const ligandSdfPicker = createFilePicker(".sdf");
  const proteinPdbPicker = createFilePicker(".pdb");
  const ligandSdf = ligandSdfPicker.fileInput;
  const proteinPdb = proteinPdbPicker.fileInput;
  const ligandIndex = createNumberInput("Ligand index", 0);
  const fixProtein = createCheckbox(false);
  const runtime = backendSection();
  runtime.setBackends(["local", "slurm"], "local");

  const partialCharge = createInput("text", "am1bcc");
  partialCharge.value = "am1bcc";
  const offToolkit = createInput("text", "ambertools");
  offToolkit.value = "ambertools";
  const hostMin = createNumberInput("Host min distance (nm)", 0.5);
  const hostMax = createNumberInput("Host max distance (nm)", 1.5);
  const protocolRepeats = createNumberInput("Protocol repeats (optional)", "");
  const runQuickrun = true;
  const settingsOverrides = createTextarea("Additional overrides JSON (optional)");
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
  const settingsFilter = createInput("text", "Filter settings...");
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

  const isScalar = (value) => {
    return (
      typeof value === "string" ||
      typeof value === "number" ||
      typeof value === "boolean" ||
      value === null
    );
  };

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
      // Try to coerce simple Python-like lists (['a', 1, True])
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
      const empty = node("div", "No settings found.");
      empty.style.color = "var(--muted, #64748b)";
      settingsRows.replaceChildren(empty);
      return;
    }
    settingsTable.replaceChildren(
      node("strong", "Setting"),
      node("strong", "Default"),
      node("strong", "Override")
    );
    settingsRows.replaceChildren(
      ...rows.map((row) => {
        const line = document.createElement("div");
        line.style.display = "grid";
        line.style.gridTemplateColumns = "2fr 1.5fr 1.5fr";
        line.style.gap = "0.5rem";
        line.style.alignItems = "center";
        const label = document.createElement("div");
        label.textContent = row.path;
        label.style.fontSize = "0.85rem";
        const def = document.createElement("div");
        const defText =
          row.kind === "unit"
            ? `${row.value.val} ${row.value.unit}`
            : JSON.stringify(row.value);
        def.textContent = defText;
        def.style.color = "var(--muted, #64748b)";
        def.style.fontSize = "0.8rem";
        let input;
        if (row.kind === "boolean") {
          const current = overrides.has(row.path)
            ? Boolean(overrides.get(row.path))
            : Boolean(row.value);
          input = createCheckbox(current);
          input.onchange = () => {
            if (input.checked === Boolean(row.value)) {
              overrides.delete(row.path);
              overridesRaw.delete(row.path);
            } else {
              overrides.set(row.path, input.checked);
              overridesRaw.set(row.path, String(input.checked));
            }
          };
        } else {
          input = createInput("text", "");
          input.placeholder = "Override";
          input.value = overridesRaw.get(row.path) || "";
          input.oninput = () => {
            overridesRaw.set(row.path, input.value);
            if (!input.value.trim()) {
              overrides.delete(row.path);
              overridesRaw.delete(row.path);
              return;
            }
            const parsed = parseOverrideValue(input.value, row.kind, row.value);
            overrides.set(row.path, parsed === null ? input.value : parsed);
          };
        }
        line.appendChild(label);
        line.appendChild(def);
        line.appendChild(input);
        return line;
      })
    );
  };

  const loadSettings = async () => {
    try {
      const loading = node("div", "Loading settings...");
      loading.style.color = "var(--muted, #64748b)";
      settingsRows.replaceChildren(loading);
      const basePath = window.__BASE_PATH__ || "";
      const res = await fetch(`${basePath}/api/v1/ext/fep/openfe-abfe/settings`, {
        credentials: "same-origin",
      });
      if (!res.ok) {
        throw new Error("Failed to load settings");
      }
      const payload = await res.json();
      if (!payload || !payload.settings) {
        throw new Error("No settings returned");
      }
      const rows = flattenSettings(payload.settings);
      settingsTitle.textContent = `Advanced protocol settings (${rows.length})`;
      renderSettings(rows);
      settingsFilter.oninput = () => {
        const query = settingsFilter.value.toLowerCase();
        const filtered = rows.filter((row) => row.path.toLowerCase().includes(query));
        renderSettings(filtered);
      };
    } catch (err) {
      const error = node("div", `Unable to load settings: ${err.message || err}`);
      error.style.color = "var(--danger-dark, #b91c1c)";
      settingsRows.replaceChildren(error);
    }
  };

  const toolSection = document.createElement("div");
  toolSection.style.display = "grid";
  toolSection.style.gap = "1rem";
  toolSection.style.alignContent = "start";
  toolSection.style.border = "1px solid var(--border, #e2e8f0)";
  toolSection.style.borderRadius = "0.6rem";
  toolSection.style.padding = "0.8rem";
  const toolHeader = document.createElement("div");
  toolHeader.textContent = "Tool settings";
  toolHeader.style.fontWeight = "600";
  toolSection.appendChild(toolHeader);
  toolSection.appendChild(
    row([
      buildFormField("Ligand SDF file", ligandSdfPicker.wrap),
      buildFormField("Protein PDB file", proteinPdbPicker.wrap),
    ])
  );
  toolSection.appendChild(
    row([
      buildFormField("Ligand index", ligandIndex),
      buildFormField(
        "Fix protein PDB",
        fixProtein,
        "May be necessary for Schrödinger-based PDB files."
      ),
    ])
  );
  toolSection.appendChild(
    row([
      buildFormField("Charge method", partialCharge),
      buildFormField("OpenFF backend", offToolkit),
    ])
  );
  toolSection.appendChild(
    row([
      buildFormField("Host min distance (nm)", hostMin),
      buildFormField("Host max distance (nm)", hostMax),
      buildFormField("Protocol repeats", protocolRepeats),
    ])
  );
  toolSection.appendChild(settingsContainer);
  toolSection.appendChild(buildFormField("Additional overrides", settingsOverrides));

  const layout = document.createElement("div");
  layout.style.display = "grid";
  layout.style.gap = "1.5rem";
  layout.style.gridTemplateColumns = "3fr 1fr";
  layout.style.alignItems = "start";
  layout.appendChild(toolSection);
  layout.appendChild(runtime.panel);

  form.appendChild(layout);

  const actions = submitBar("Run OpenFE ABFE");

  actions.button.onclick = async () => {
    try {
      actions.setBusy(true);
      actions.setStatus("Submitting job...");
      const basePath = window.__BASE_PATH__ || "";
      if (!ligandSdf.files?.length || !proteinPdb.files?.length) {
        throw new Error("Please select both ligand SDF and protein PDB files.");
      }
      const formData = new FormData();
      formData.append("ligand_sdf", ligandSdf.files[0]);
      formData.append("protein_pdb", proteinPdb.files[0]);
      formData.append("ligand_index", String(Number(ligandIndex.value || 0)));
      formData.append("fix_protein_pdb", fixProtein.checked ? "true" : "false");
      formData.append("backend", runtime.backendSelect.value);
      formData.append("job_name", runtime.jobName.value || "");
      if (runtime.backendSelect.value === "slurm") {
        if (runtime.slurm.partition.value) {
          formData.append("slurm_partition", runtime.slurm.partition.value);
        }
        if (runtime.slurm.time.value) {
          formData.append("slurm_time", runtime.slurm.time.value);
        }
        if (runtime.slurm.account.value) {
          formData.append("slurm_account", runtime.slurm.account.value);
        }
        if (runtime.slurm.sbatchOptions.value) {
          formData.append("sbatch_options", runtime.slurm.sbatchOptions.value);
        }
        runtime.slurm.envPackFile.appendToFormData(
          formData,
          "slurm_env_pack_file",
          "slurm_env_pack_path"
        );
        runtime.slurm.wheelhouseFile.appendToFormData(
          formData,
          "slurm_wheelhouse_file",
          "slurm_wheelhouse_path"
        );
        runtime.slurm.requirementsFile.appendToFormData(
          formData,
          "slurm_requirements_file",
          "slurm_requirements_path"
        );
      }
      formData.append("partial_charge_method", partialCharge.value || "am1bcc");
      formData.append("off_toolkit_backend", offToolkit.value || "ambertools");
      formData.append("host_min_distance_nm", String(Number(hostMin.value || 0.5)));
      formData.append("host_max_distance_nm", String(Number(hostMax.value || 1.5)));
      if (protocolRepeats.value) {
        formData.append("protocol_repeats", String(Number(protocolRepeats.value)));
      }
      formData.append("run_quickrun", "true");
      const overridesObj = {};
      overrides.forEach((value, key) => {
        overridesObj[key] = value;
      });
      const extraOverrides = parseJson(settingsOverrides.value);
      formData.append(
        "settings_overrides",
        JSON.stringify({ ...overridesObj, ...extraOverrides })
      );

      const res = await fetch(`${basePath}/api/v1/ext/fep/openfe-abfe/run-upload`, {
        method: "POST",
        body: formData,
        credentials: "same-origin",
      });
      if (!res.ok) {
        const text = await res.text();
        throw new Error(text || "Failed to submit job");
      }
      const response = await res.json();
      actions.setStatus(`Job submitted: ${response.job_id}`, "success");
    } catch (err) {
      actions.setStatus(`Error: ${err.message || err}`, "error");
    } finally {
      actions.setBusy(false);
    }
  };

  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";
  container.appendChild(toolHero("OpenFE ABFE", "Configure and run absolute binding free-energy jobs."));
  container.appendChild(form);
  container.appendChild(actions.container);
  loadSettings();
  return container;
};

const buildOpenfeAnalysisPanel = () => {
  const panel = section("OpenFE ABFE Analysis");
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";
  panel.appendChild(container);

  const intro = document.createElement("div");
  intro.textContent = "Inspect generated leg analyses and associated images.";
  intro.style.color = "var(--muted, #64748b)";

  const jobSelect = document.createElement("select");
  jobSelect.style.padding = "0.5rem 0.7rem";
  jobSelect.style.border = "1px solid #e2e8f0";
  jobSelect.style.borderRadius = "0.6rem";
  jobSelect.style.minWidth = "320px";

  const refreshJobs = document.createElement("button");
  refreshJobs.textContent = "Refresh jobs";
  refreshJobs.style.border = "1px solid #e2e8f0";
  refreshJobs.style.borderRadius = "0.6rem";
  refreshJobs.style.padding = "0.5rem 0.8rem";
  refreshJobs.style.background = "#f8fafc";
  refreshJobs.style.cursor = "pointer";

  const actions = submitBar("Analyze");

  const controls = row([
    field("Job", jobSelect, { required: true, tip: "Select a finished OpenFE ABFE job." }),
  ]);
  const controlActions = document.createElement("div");
  controlActions.style.display = "flex";
  controlActions.style.gap = "0.8rem";
  controlActions.style.alignItems = "center";
  controlActions.style.flexWrap = "wrap";
  controlActions.appendChild(refreshJobs);
  controlActions.appendChild(actions.button);

  const results = document.createElement("div");
  results.style.display = "grid";
  results.style.gap = "1rem";

  const loadJobs = async () => {
    try {
      const basePath = window.__BASE_PATH__ || "";
      const res = await fetch(`${basePath}/api/v1/ext/fep/openfe-abfe/jobs`, {
        credentials: "same-origin",
      });
      const payload = await res.json();
      jobSelect.replaceChildren();
      (payload.items || []).forEach((job) => {
        const option = document.createElement("option");
        option.value = job.job_id;
        option.textContent = formatJobOptionLabel(job, { includeStarted: true });
        jobSelect.appendChild(option);
      });
      if (!jobSelect.options.length) {
        const option = document.createElement("option");
        option.value = "";
        option.textContent = "No jobs found";
        jobSelect.appendChild(option);
      }
      actions.setStatus("");
    } catch (err) {
      actions.setStatus(`Failed to load jobs: ${err.message || err}`, "error");
    }
  };

  const openImageModal = (image) => {
    const modal = document.createElement("div");
    modal.style.position = "fixed";
    modal.style.inset = "0";
    modal.style.background = "rgba(15, 23, 42, 0.7)";
    modal.style.display = "flex";
    modal.style.alignItems = "center";
    modal.style.justifyContent = "center";
    modal.style.zIndex = "999";

    const content = document.createElement("div");
    content.style.background = "white";
    content.style.borderRadius = "0.8rem";
    content.style.padding = "1rem";
    content.style.maxWidth = "90vw";
    content.style.maxHeight = "90vh";
    content.style.display = "grid";
    content.style.gap = "0.6rem";

    const header = document.createElement("div");
    header.style.display = "flex";
    header.style.justifyContent = "space-between";
    header.style.alignItems = "center";
    const title = document.createElement("strong");
    title.textContent = image.name;
    const close = document.createElement("button");
    close.textContent = "Close";
    close.style.border = "1px solid #e2e8f0";
    close.style.borderRadius = "0.6rem";
    close.style.padding = "0.3rem 0.8rem";
    close.style.cursor = "pointer";
    header.appendChild(title);
    header.appendChild(close);

    const img = document.createElement("img");
    img.src = image.url;
    img.alt = image.name;
    img.style.maxWidth = "100%";
    img.style.maxHeight = "70vh";
    img.style.transformOrigin = "top left";
    let zoom = 1;
    const updateCursor = () => {
      img.style.cursor = zoom >= 2 ? "zoom-out" : "zoom-in";
    };
    updateCursor();
    img.onclick = () => {
      zoom = zoom >= 2 ? 1 : zoom + 0.5;
      img.style.transform = `scale(${zoom})`;
      updateCursor();
    };
    img.onmousemove = updateCursor;

    const imgScroll = document.createElement("div");
    imgScroll.style.overflow = "auto";
    imgScroll.style.maxHeight = "70vh";
    imgScroll.style.maxWidth = "80vw";
    const imgInner = document.createElement("div");
    imgInner.style.display = "inline-block";
    imgInner.appendChild(img);
    imgScroll.appendChild(imgInner);

    content.appendChild(header);
    content.appendChild(imgScroll);
    modal.appendChild(content);
    modal.onclick = () => document.body.removeChild(modal);
    close.onclick = () => document.body.removeChild(modal);
    content.onclick = (event) => event.stopPropagation();
    document.body.appendChild(modal);
  };

  const renderAnalysis = (payload) => {
    results.replaceChildren();
    (payload.legs || []).forEach((leg) => {
      const legCard = document.createElement("div");
      legCard.style.border = "1px solid #e2e8f0";
      legCard.style.borderRadius = "0.6rem";
      legCard.style.padding = "0.4rem 0.8rem";

      const title = document.createElement("button");
      const caret = document.createElement("span");
      caret.textContent = "▸";
      caret.style.fontSize = "0.9rem";
      caret.style.color = "#475569";
      const titleText = document.createElement("span");
      titleText.textContent = `${leg.label} · ${leg.name}`;
      title.style.fontWeight = "600";
      title.style.background = "transparent";
      title.style.border = "none";
      title.style.cursor = "pointer";
      title.style.width = "100%";
      title.style.textAlign = "left";
      title.style.display = "flex";
      title.style.alignItems = "center";
      title.style.gap = "0.5rem";
      title.setAttribute("aria-expanded", "false");
      title.appendChild(caret);
      title.appendChild(titleText);

      const yaml = document.createElement("pre");
      yaml.textContent = leg.yaml || "No YAML status found.";
      yaml.style.background = "#0f172a";
      yaml.style.color = "#e2e8f0";
      yaml.style.padding = "0.6rem";
      yaml.style.borderRadius = "0.6rem";
      yaml.style.whiteSpace = "pre-wrap";
      yaml.style.maxHeight = "320px";
      yaml.style.overflow = "auto";
      setTimeout(() => {
        yaml.scrollTop = yaml.scrollHeight;
      }, 0);

      const imageGrid = document.createElement("div");
      imageGrid.style.display = "grid";
      imageGrid.style.gap = "0.6rem";
      imageGrid.style.gridTemplateColumns = "repeat(auto-fit, minmax(180px, 1fr))";
      (leg.images || []).forEach((image) => {
        const imgWrap = document.createElement("div");
        imgWrap.style.display = "grid";
        imgWrap.style.gap = "0.3rem";
        const img = document.createElement("img");
        img.src = image.url;
        img.alt = image.name;
        img.style.width = "100%";
        img.style.borderRadius = "0.4rem";
        img.style.cursor = "zoom-in";
        img.onclick = () => openImageModal(image);
        const label = document.createElement("span");
        label.textContent = image.name;
        label.style.fontSize = "0.75rem";
        label.style.color = "#64748b";
        imgWrap.appendChild(img);
        imgWrap.appendChild(label);
        imageGrid.appendChild(imgWrap);
      });

      const content = document.createElement("div");
      content.style.display = "none";
      content.style.marginTop = "0.6rem";
      title.onclick = () => {
        const isOpening = content.style.display === "none";
        content.style.display = isOpening ? "block" : "none";
        caret.textContent = isOpening ? "▾" : "▸";
        title.setAttribute("aria-expanded", isOpening ? "true" : "false");
        if (isOpening) {
          setTimeout(() => {
            yaml.scrollTop = yaml.scrollHeight;
          }, 0);
        }
      };
      content.appendChild(yaml);
      if (leg.images && leg.images.length) {
        content.appendChild(imageGrid);
      }
      legCard.appendChild(title);
      legCard.appendChild(content);
      results.appendChild(legCard);
    });
  };

  actions.button.onclick = async () => {
    if (!jobSelect.value) {
      actions.setStatus("Select a job to analyze.", "error");
      return;
    }
    actions.setBusy(true);
    actions.setStatus("Loading analysis...");
    try {
      const basePath = window.__BASE_PATH__ || "";
      const res = await fetch(
        `${basePath}/api/v1/ext/fep/openfe-abfe/analysis/${jobSelect.value}`,
        { credentials: "same-origin" }
      );
      if (!res.ok) {
        throw new Error("Analysis not available.");
      }
      const payload = await res.json();
      actions.setStatus("");
      renderAnalysis(payload);
    } catch (err) {
      actions.setStatus(`Analysis failed: ${err.message || err}`, "error");
    } finally {
      actions.setBusy(false);
    }
  };

  refreshJobs.onclick = loadJobs;

  container.appendChild(intro);
  container.appendChild(controls);
  container.appendChild(controlActions);
  container.appendChild(actions.status);
  container.appendChild(results);
  loadJobs();
  return panel;
};

const buildOpenfePanel = () => {
  const container = document.createElement("div");
  container.style.display = "grid";
  container.style.gap = "1rem";

  const tabs = document.createElement("div");
  tabs.style.display = "flex";
  tabs.style.gap = "0.6rem";
  tabs.style.flexWrap = "wrap";
  tabs.style.borderBottom = "1px solid #e2e8f0";
  tabs.style.paddingBottom = "0.5rem";

  const runButton = document.createElement("button");
  runButton.textContent = "Run";
  runButton.style.border = "1px solid #e2e8f0";
  runButton.style.borderRadius = "0.2rem 0.2rem 0 0";
  runButton.style.padding = "0.5rem 1rem";
  runButton.style.cursor = "pointer";

  const analysisButton = document.createElement("button");
  analysisButton.textContent = "Analysis";
  analysisButton.style.border = "1px solid #e2e8f0";
  analysisButton.style.borderRadius = "0.2rem 0.2rem 0 0";
  analysisButton.style.padding = "0.5rem 1rem";
  analysisButton.style.cursor = "pointer";

  const content = document.createElement("div");
  const runPanel = buildOpenfeForm();
  const analysisPanel = buildOpenfeAnalysisPanel();

  const setActive = (panel, button) => {
    [runButton, analysisButton].forEach((btn) => {
      btn.style.background = "transparent";
      btn.style.borderColor = "var(--tab-border, #e2e8f0)";
      btn.style.color = "var(--tab-ink, #0f172a)";
      btn.style.borderBottom = "2px solid transparent";
    });
    button.style.background = "transparent";
    button.style.borderColor = "var(--tab-active-border, #0ea5a4)";
    button.style.color = "var(--tab-active-ink, #0f766e)";
    button.style.borderBottom = "2px solid var(--tab-active-border, #0ea5a4)";
    content.replaceChildren(panel);
  };

  runButton.onclick = () => setActive(runPanel, runButton);
  analysisButton.onclick = () => setActive(analysisPanel, analysisButton);
  tabs.appendChild(runButton);
  tabs.appendChild(analysisButton);
  setActive(runPanel, runButton);

  container.appendChild(tabs);
  container.appendChild(content);
  return container;
};

const buildOpenfeAbfePanel = () => buildOpenfePanel();

export { buildOpenfeAbfePanel };
