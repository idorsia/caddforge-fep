/** Interactive hybrid RBFE editor using the shared FEP network canvas. */
import { buildNetworkCanvas } from '../../assets/network-canvas.js';
import { createMappingViewer } from './rbfe-mapping-view.js';

const endpoint = '/api/v1/ext/fep/rbfe/network';

export function mount(host, initial) {
  let context = initial;
  let busy = false, loading = false, dirty = false;
  let selection = [], selectedEdge = null, choices = [], routes = [];
  let groups = [], reviewSelection = null;
  let topologyReport = null, previewMode = null, previewCanvas = null;
  let comparisonHub = '', publishedComparison = false, comparisonBasis = '';
  let connectionSuggestions = null, connectionsBasis = '', reviewingWeak = false;
  let datasetPreview = null, appliedDataset = null, attachedBundle = null;
  let attachmentError = '';
  const previews = new Map();
  const similarities = new Map();
  const storageKey = `caddforge:hybrid-rbfe:${window.__BASE_PATH__ || ''}:${initial.draftId}`;
  const previewKey = `${storageKey}:dataset-preview`;
  const root = document.createElement('div');
  root.className = 'network-editor';
  const toolbar = document.createElement('div');
  toolbar.className = 'network-editor-toolbar';
  const compare = document.createElement('section');
  compare.className = 'rbfe-proposals';
  const connections = document.createElement('section');
  connections.className = 'rbfe-connections';
  connections.setAttribute('aria-label', 'Network connections');
  const status = document.createElement('div');
  status.setAttribute('role', 'status');
  const inspector = document.createElement('aside');
  const graphHost = document.createElement('div');
  graphHost.className = 'rbfe-network-work-area';
  const fields = document.createElement('div');
  const filter = document.createElement('select');
  const search = document.createElement('input');
  search.type = 'search';
  search.placeholder = 'Find a ligand';
  search.setAttribute('aria-label', 'Find a ligand');
  filter.setAttribute('aria-label', 'Filter by network component');

  function button(label, fn, container = toolbar, primary = false) {
    const element = document.createElement('button');
    element.type = 'button';
    element.className = primary ? 'btn primary' : 'btn';
    element.textContent = label;
    element.onclick = fn;
    container.append(element);
    return element;
  }

  function text(container, value, tag = 'p') {
    const element = document.createElement(tag);
    element.textContent = value;
    container.append(element);
    return element;
  }

  function image(container, svg, label) {
    if (!svg) return;
    const img = document.createElement('img');
    img.src = `data:image/svg+xml;charset=utf-8,${encodeURIComponent(svg)}`;
    img.alt = label;
    img.className = 'rbfe-inspector-molecule';
    container.append(img);
  }

  async function request(action, body) {
    return context.apiPost(`${endpoint}/${action}`, {
      body: JSON.stringify(body), headers: {'Content-Type': 'application/json'}, signal: context.signal,
    });
  }

  function showSimilarity(source, target) {
    const label = text(inspector, 'Morgan Tanimoto: calculating…');
    label.title = 'Radius 2 · 2,048 bits · prepared ligands with explicit hydrogens';
    const key = JSON.stringify([source.ligand_id, target.ligand_id].sort());
    const lookup = similarities.get(key) ?? request('similarity', {source, target});
    similarities.set(key, lookup);
    void lookup.then(({morgan_tanimoto}) => {
      label.textContent = `Morgan Tanimoto: ${morgan_tanimoto.toFixed(3)}`;
    }, () => {
      if (similarities.get(key) === lookup) similarities.delete(key);
      label.textContent = 'Morgan Tanimoto unavailable';
    });
  }

  function setDirty(value, patch) {
    dirty = value;
    context.setDirty(value, patch);
    save.disabled = busy || !editor.getNetwork() || !dirty || previewMode !== null || staleDataset();
    try {
      if (value) localStorage.setItem(storageKey, JSON.stringify({
        network: editor.getNetwork(), reviewSelection, appliedDataset,
        inputBasis: sourceBasis(),
      }));
      else localStorage.removeItem(storageKey);
    } catch {
      if (value) status.textContent = 'Browser storage is full. Save your network before leaving.';
    }
  }

  async function work(label, fn) {
    if (busy) return;
    busy = true;
    context.setBusy(true);
    for (const element of [toolbar, fields, connections, compare, graphHost]) element.inert = true;
    status.textContent = label;
    try {
      await fn();
    } catch (error) {
      if (!context.signal.aborted) status.textContent = error.message || String(error);
    } finally {
      busy = false;
      for (const element of [toolbar, fields, connections, compare, graphHost]) element.inert = false;
      context.setBusy(false);
      save.disabled = !dirty || previewMode !== null || staleDataset();
    }
  }

  function recalculate(network) {
    const links = new Map(network.nodes.map(node => [node.ligand_id, []]));
    for (const edge of network.edges) {
      links.get(edge.source_id)?.push(edge.target_id);
      links.get(edge.target_id)?.push(edge.source_id);
    }
    const seen = new Set();
    const next = [];
    for (const id of [...links.keys()].sort()) {
      if (seen.has(id)) continue;
      const group = [id];
      seen.add(id);
      for (const node of group) {
        for (const other of links.get(node)) if (!seen.has(other)) {
          seen.add(other);
          group.push(other);
        }
      }
      next.push(group);
    }
    if (JSON.stringify(groups) !== JSON.stringify(next)) {
      groups = next;
      filter.replaceChildren(new Option('All components', ''));
      groups.forEach((group, index) => filter.add(new Option(`Component ${index + 1} · ${group.length} ligands`, String(index))));
    }
    return groups;
  }

  function inspect() {
    const network = editor.getNetwork();
    inspector.replaceChildren();
    if (!network) return;
    const names = new Map(network.nodes.map(node => [node.ligand_id, node.display_name]));
    if (selectedEdge) {
      const edge = network.edges.find(item => item.edge_id === selectedEdge);
      if (edge) {
        text(inspector, `${names.get(edge.source_id)} → ${names.get(edge.target_id)}`, 'h4');
        text(inspector, `Mapping score ${edge.score.toFixed(2)} · ${Object.keys(edge.atom_map).length} mapped atoms`);
        const previous = network.edge_results?.find(item => item.edge_id === edge.edge_id);
        if (previous) {
          const result = previous.ddg == null ? previous.status : `${previous.ddg.toFixed(2)} kcal/mol`;
          const spread = previous.spread == null ? 'spread unavailable' : `spread ${previous.spread.toFixed(2)} kcal/mol`;
          text(inspector, `Recorded ΔΔG ${result} · ${spread}`);
          text(inspector, `Source job ${previous.source_job_id}`, 'small');
        }
        showSimilarity(
          network.nodes.find(node => node.ligand_id === edge.source_id),
          network.nodes.find(node => node.ligand_id === edge.target_id),
        );
        if (edge.score < network.minimum_score) {
          text(inspector, edge.weak_accepted ? 'Below cutoff · reviewed' : 'Below cutoff · review before saving', 'strong');
        }
        button('Inspect or replace mapping', () => inspectPair(edge.source_id, edge.target_id), inspector);
        if (edge.score < network.minimum_score && !edge.weak_accepted) {
          button('Accept weak mapping', () => {
            editor.updateNetwork({...network, edges: network.edges.map(item => item === edge ? {...item, weak_accepted: true} : item)});
          }, inspector);
        }
      }
    } else if (selection.length === 2) {
      text(inspector, selection.map(key => names.get(key)).join(' → '), 'h4');
      button('Compare mappings', () => inspectPair(...selection), inspector);
      button('Find intermediates', () => void work('Searching possible routes…', async () => {
        choices = [];
        routes = (await request('bridge', pair(...selection))).routes;
        status.textContent = routes.length ? 'Review a proposed route.' : 'No viable route found within the search limits.';
        inspect();
      }), inspector);
    } else if (selection.length === 1) {
      const node = network.nodes.find(item => item.ligand_id === selection[0]);
      if (node) {
        text(inspector, node.display_name, 'h4');
        text(inspector, `Charge ${node.formal_charge} · ${node.source_kind === 'generated' ? 'Generated intermediate' : node.source_key}`);
        image(inspector, node.svg, node.display_name);
        if (node.affinity) text(inspector, `Experimental energy ${node.affinity.dg.toFixed(2)} kcal/mol`);
        if (network.reference_id === node.ligand_id) {
          text(inspector, 'Reference compound', 'strong');
          const label = document.createElement('label');
          const proxy = ['IC50', 'pIC50'].includes(network.validation?.measurement);
          label.textContent = proxy ? 'Reference apparent energy (kcal/mol)' : 'Measured ΔG (kcal/mol)';
          const energy = document.createElement('input');
          energy.type = 'number';
          energy.step = 'any';
          energy.placeholder = node.affinity ? String(node.affinity.dg.toFixed(3)) : 'Optional';
          energy.value = network.reference_dg ?? '';
          energy.onchange = () => {
            if (energy.validity.valid) {
              editor.updateNetwork({...network, reference_dg: energy.value === '' ? null : energy.valueAsNumber});
            }
          };
          label.append(energy);
          inspector.append(label);
          button('Use automatic reference', () => editor.updateNetwork({...network, reference_id:null, reference_dg:null}), inspector);
        } else {
          button('Set as reference', () => editor.updateNetwork({...network, reference_id:node.ligand_id, reference_dg:null}), inspector);
        }
      }
    } else {
      text(inspector, `${network.nodes.length} ligands · ${network.edges.length} transformations`, 'h4');
      text(inspector, 'Select two ligands to compare a mapping or find intermediates.');
    }
    choices.forEach((item, index) => {
      const entry = document.createElement('details');
      entry.open = index === 0;
      text(entry, `Mapping ${index + 1} · ${item.edge.score.toFixed(2)}`, 'summary');
      const acceptLabel = item.edge.score < network.minimum_score ? 'Accept weak mapping' : 'Use mapping';
      const accept = () => {
        const edge = {...item.edge, weak_accepted: item.edge.score < network.minimum_score};
        const edges = network.edges.filter(old =>
          !([edge.source_id, edge.target_id].includes(old.source_id) && [edge.source_id, edge.target_id].includes(old.target_id)));
        choices = [];
        editor.updateNetwork({...network, edges: [...edges, edge]});
      };
      button('View atom mapping', () => mappingViewer.open(
        item.edge, item.first, item.second, names.get(item.edge.source_id), names.get(item.edge.target_id),
        acceptLabel, accept,
      ), entry);
      button(acceptLabel, accept, entry);
      inspector.append(entry);
    });
    for (const route of routes) {
      const entry = document.createElement('details');
      text(entry, route.nodes.map(node => node.display_name).join(' → '), 'summary');
      text(entry, `Weakest mapping ${route.weakest_score.toFixed(2)} · ${route.new_transformations} new transformations`);
      route.nodes.forEach(node => image(entry, node.svg, node.display_name));
      const routeNames = new Map(route.nodes.map(node => [node.ligand_id, node.display_name]));
      route.edges.forEach(edge => {
        const source = routeNames.get(edge.source_id);
        const target = routeNames.get(edge.target_id);
        text(entry, `${source} → ${target} · ${edge.score.toFixed(2)}`);
        button('View atom mapping', () => mappingViewer.open(edge, edge.first, edge.second, source, target), entry);
      });
      button('Accept poses and mappings', () => {
        const nodes = new Map(network.nodes.map(node => [node.ligand_id, node]));
        const edges = new Map(network.edges.map(edge => [edge.edge_id, edge]));
        route.nodes.forEach(node => { if (!nodes.has(node.ligand_id)) nodes.set(node.ligand_id, node); });
        route.edges.forEach(({first, second, ...edge}) => {
          if (!edges.has(edge.edge_id)) edges.set(edge.edge_id, edge);
        });
        routes = [];
        const updated = {...network, nodes:[...nodes.values()], edges:[...edges.values()]};
        editor.updateNetwork(updated);
      }, entry);
      inspector.append(entry);
    }
    if (groups.length > 1) {
      const section = document.createElement('fieldset');
      section.className = 'rbfe-component-controls';
      text(section, 'Components to run', 'legend');
      groups.forEach((group, index) => {
        const label = document.createElement('label');
        const checkbox = document.createElement('input');
        checkbox.type = 'checkbox';
        checkbox.disabled = group.length === 1;
        checkbox.checked = group.every(id => reviewSelection?.includes(id));
        checkbox.onchange = () => {
          const selected = new Set(reviewSelection || []);
          for (const id of group) checkbox.checked ? selected.add(id) : selected.delete(id);
          reviewSelection = [...selected];
          setDirty(true);
        };
        label.append(checkbox, ` Component ${index + 1} · ${group.length === 1 ? 'isolated ligand' : `${group.length} ligands`}`);
        section.append(label);
      });
      inspector.append(section);
    }
  }

  const pair = (source_id, target_id) => ({network: editor.getNetwork(), source_id, target_id});
  const inspectPair = (a, b) => void work('Checking atom mappings…', async () => {
    choices = (await request('mappings', pair(a, b))).choices;
    routes = [];
    status.textContent = choices.length ? 'Choose a mapping.' : 'No viable direct mapping.';
    inspect();
  });

  function setNetwork(payload, changed) {
    loading = true;
    const network = payload.network;
    recalculate(network);
    reviewSelection = network.selected_edge_ids === null ? null : [...new Set(
      network.edges.filter(edge => network.selected_edge_ids.includes(edge.edge_id))
        .flatMap(edge => [edge.source_id, edge.target_id]),
    )];
    choices = [];
    routes = [];
    connectionSuggestions = null;
    reviewingWeak = false;
    editor.setNetwork(payload);
    loading = false;
    setDirty(changed);
    inspect();
  }

  const inputs = () => ({
    network_bundle: context.config.network_bundle || null,
    protein_pdb: context.config.protein_pdb || null, ligand_sdfs: context.config.ligand_sdfs || [],
    cofactor_sdfs: context.config.cofactor_sdfs || [], input_networks: context.config.input_networks || [],
    allow_charge_change: context.config.allow_charge_change ?? null,
    minimum_mapping_score: context.config.minimum_mapping_score ?? null,
    planning_mode: context.config.planning_mode === 'manual' ? 'manual' : 'automatic',
  });

  const build = button('Build or extend', () => void work('Planning candidate edges…', async () => {
    const network = editor.getNetwork();
    const next = await request('plan', {...inputs(), draft: network || null});
    resetComparison();
    setNetwork(next, true);
    renderCompare();
    status.textContent = network ? 'Review the updated network.' : 'Review the proposed network.';
  }));
  const save = button('Save network', () => void work('Validating network…', async () => {
    if (staleDataset()) throw new Error('Generate and use a map for the updated inputs before saving.');
    const network = {...editor.getNetwork()};
    if (groups.length > 1) {
      network.selected_edge_ids = network.edges.filter(edge =>
        reviewSelection?.includes(edge.source_id) && reviewSelection?.includes(edge.target_id)).map(edge => edge.edge_id);
      if (!network.selected_edge_ids.length) throw new Error('Select at least one connected component to run.');
    } else network.selected_edge_ids = null;
    if (pendingWeak(network).length) {
      reviewingWeak = true;
      renderConnections();
      focusConnectionReview();
      throw new Error('Accept the listed weak mappings or remove them from the network before saving.');
    }
    const result = await request('save', network);
    attachedBundle = result.path;
    attachmentError = '';
    if (appliedDataset) {
      appliedDataset = null;
      rememberPreview(null);
      resetComparison();
    }
    setDirty(false, {
      network_bundle: result.path, protein_pdb: null, ligand_sdfs: [], input_networks: [],
      cofactor_sdfs: [], operation_mode: 'run', compare_topologies: false, validation_sdf: null,
      prioritize_reference_analogue: false,
    });
    renderCompare();
    status.textContent = 'Reviewed network saved.';
  }), toolbar, true);
  save.disabled = true;
  toolbar.append(search, filter);
  search.oninput = filter.onchange = () => editor.refresh();

  function resetComparison() {
    topologyReport = null;
    previewMode = null;
    publishedComparison = false;
    comparisonBasis = '';
    datasetPreview = null;
    previews.clear();
  }

  function showNetworkPreview(candidate) {
    if (!candidate) {
      editor.root.hidden = false;
      previewCanvas?.dispose();
      previewCanvas?.root.remove();
      previewCanvas = null;
      return;
    }
    if (!previewCanvas) {
      previewCanvas = buildNetworkCanvas({hostManaged: true, directed: true, readOnly: true});
      graphHost.append(previewCanvas.root);
    }
    const sample = structuredClone(candidate);
    for (const node of sample.network.nodes) {
      node.layout_x = node.layout_y = null;
    }
    if (sample.network.topology === 'star') {
      const first = sample.network.edges[0];
      const hub = first && [first.source_id, first.target_id].find(id =>
        sample.network.edges.every(edge => edge.source_id === id || edge.target_id === id));

      const ordered = sample.network.nodes.filter(node => node.ligand_id !== hub);
      const center = sample.network.nodes.find(node => node.ligand_id === hub);
      if (center && ordered.length && ordered.length === sample.network.edges.length) {
        const radius = Math.max(240, ordered.length * 42);
        center.layout_x = center.layout_y = radius + 130;
        ordered.forEach((node, index) => {
          const angle = 2 * Math.PI * index / ordered.length;
          node.layout_x = center.layout_x + radius * Math.cos(angle);
          node.layout_y = center.layout_y + radius * Math.sin(angle);
        });
      }
    }
    editor.root.hidden = true;
    previewCanvas.setNetwork(sample);
  }

  function comparisonKey(network) {
    return JSON.stringify([network.nodes.map(node => [node.ligand_id, node.partial_charges]),
      network.edges.map(edge => [edge.edge_id, edge.score, edge.weak_accepted]), network.reference_id,
      network.reference_dg, network.minimum_score, network.allow_charge_change]);
  }

  const pendingWeak = network => network.edges.filter(edge => edge.score < network.minimum_score && !edge.weak_accepted);
  const focusConnectionReview = (section = 'weak') => requestAnimationFrame(() =>
    connections.querySelector(`[data-review="${section}"] h4`)?.focus());

  function renderConnections() {
    connections.replaceChildren();
    const network = editor.getNetwork();
    if (!network || (context.config.validation_sdf && !appliedDataset) || previews.has(previewMode)) return;
    if (connectionSuggestions && connectionsBasis !== comparisonKey(network)) connectionSuggestions = null;
    const pending = pendingWeak(network);
    if (groups.length < 2 && !pending.length) return;

    const bar = document.createElement('div');
    bar.className = 'rbfe-connection-bar';
    connections.append(bar);
    const actions = document.createElement('div');
    actions.className = 'network-editor-toolbar';
    const messages = [];
    if (groups.length > 1) messages.push(`${groups.length} disconnected components`);
    if (pending.length) messages.push(`${pending.length} weak ${pending.length === 1 ? 'mapping needs' : 'mappings need'} review`);
    text(bar, messages.join(' · '), 'strong');
    bar.append(actions);
    if (groups.length > 1) {
      button(connectionSuggestions ? 'Hide suggestions' : 'Find connections', () => {
        if (connectionSuggestions) {
          connectionSuggestions = null;
          renderConnections();
          connections.querySelector('button')?.focus();
          return;
        }
        void work('Searching for mappings between components…', async () => {
          connectionSuggestions = await request('connections', network);
          connectionsBasis = comparisonKey(network);
          renderConnections();
          focusConnectionReview('suggested');
          status.textContent = 'Connection search complete.';
        });
      }, actions);
    }
    if (pending.length) {
      button(reviewingWeak ? 'Hide weak mappings' : 'Review weak mappings', () => {
        reviewingWeak = !reviewingWeak;
        renderConnections();
        if (reviewingWeak) focusConnectionReview();
        else actions.lastElementChild?.focus();
      }, actions);
    }

    const names = new Map(network.nodes.map(node => [node.ligand_id, node.display_name]));
    function review(section, title, message, items) {
      const panel = document.createElement('div');
      panel.className = 'rbfe-connection-review';
      panel.dataset.review = section;
      connections.append(panel);
      text(panel, title, 'h4').tabIndex = -1;
      text(panel, message);
      if (!items.length) return panel;
      const list = document.createElement('ul');
      panel.append(list);
      for (const {edge, first, second} of items) {
        const row = document.createElement('li');
        list.append(row);
        const source = names.get(edge.source_id), target = names.get(edge.target_id);
        text(row, `${source} → ${target}`, 'strong');
        const weak = edge.score < network.minimum_score;
        const score = text(row, `Score ${edge.score.toFixed(3)}${weak ? ' · Below cutoff' : ''}`, 'span');
        if (weak) score.className = 'rbfe-weak-score';
        if (first && second) {
          button('View atom mapping', () => mappingViewer.open(edge, first, second, source, target), row);
        }
      }
      return panel;
    }

    if (connectionSuggestions) {
      const {choices: links, remaining_components: remaining} = connectionSuggestions;
      const weak = links.filter(({edge}) => edge.score < network.minimum_score).length;
      const message = !links.length
        ? 'No compatible mappings were found between these components.'
        : remaining === 1 ? 'These connections join every component.' : `These connections leave ${remaining} components.`;
      const approval = weak ? ` Adding them approves ${weak} below the cutoff of ${network.minimum_score}.` : '';
      const panel = review('suggested', 'Suggested connections', message + approval, links);
      if (links.length) {
        button(`Add ${links.length} ${links.length === 1 ? 'connection' : 'connections'}`, () => {
          const edges = links.map(({edge}) => ({...edge, weak_accepted: edge.score < network.minimum_score}));
          connectionSuggestions = null;
          editor.updateNetwork({...network, edges: [...network.edges, ...edges]});
          status.textContent = remaining === 1
            ? 'Connections added. Save the network to keep them.'
            : `Connections added. Select the components to run before saving.`;
          save.focus();
        }, panel, true);
      }
    }
    if (pending.length && reviewingWeak) {
      const panel = review('weak', 'Weak mappings in this network', `These scores are below the cutoff of ${network.minimum_score}.`,
        pending.map(edge => ({edge})));
      button(`Accept ${pending.length} weak ${pending.length === 1 ? 'mapping' : 'mappings'}`, () => {
        const ids = new Set(pending.map(edge => edge.edge_id));
        reviewingWeak = false;
        editor.updateNetwork({
          ...network, edges: network.edges.map(edge => ids.has(edge.edge_id) ? {...edge, weak_accepted: true} : edge),
        });
        status.textContent = 'Weak mappings accepted. Save the network to keep them.';
        save.focus();
      }, panel, true);
    }
  }

  async function compareInEditor(includeWeakerLinks = false) {
    const network = editor.getNetwork();
    const result = await request('compare', {network, star_hub: comparisonHub || null, include_weaker_links: includeWeakerLinks});
    resetComparison();
    topologyReport = result;
    comparisonBasis = comparisonKey(network);
    for (const [mode, edges] of Object.entries(result.variants)) {
      const edgeIds = new Set(edges.map(edge => edge.edge_id));
      previews.set(mode, {network: {
        ...network, edges, topology: mode, selected_edge_ids: null,
        edge_results: (network.edge_results || []).filter(record => edgeIds.has(record.edge_id)),
      }});
    }
    previewMode = result.recommended;
    renderCompare();
    status.textContent = previewMode
      ? 'Previewing an alternative. Apply it to use those transformations.'
      : 'No connected alternatives found with the current mapping settings.';
  }

  function sourceBasis() {
    const {network_bundle, protein_pdb, ligand_sdfs, cofactor_sdfs, input_networks} = inputs();
    return JSON.stringify([network_bundle, protein_pdb, ligand_sdfs, cofactor_sdfs, input_networks,
      context.config.validation_sdf || null]);
  }

  function datasetInputs(config = context.config) {
    return {
      validation_sdf: config.validation_sdf, protein_pdb: config.protein_pdb,
      validation: config.validation, cofactor_sdfs: config.cofactor_sdfs || [],
      validation_topology: config.validation_topology ?? config.planning_mode ?? 'automatic',
      reference: config.reference, star_hub: config.star_hub,
      ...(config.prioritize_reference_analogue ? {prioritize_reference_analogue: true} : {}),
      allow_charge_change: config.allow_charge_change, minimum_mapping_score: config.minimum_mapping_score,
    };
  }

  function staleDataset() {
    return Boolean(appliedDataset && appliedDataset !== JSON.stringify(datasetInputs()));
  }

  function rememberPreview(value) {
    try {
      if (value) sessionStorage.setItem(previewKey, JSON.stringify(value));
      else sessionStorage.removeItem(previewKey);
    } catch { /* The preview remains available until this editor closes. */ }
  }

  function fetchPreview(id, mode, options = {}) {
    const query = mode ? `?${new URLSearchParams({topology: mode, ...options})}` : '';
    return context.apiGet(`${endpoint}/dataset-preview/${encodeURIComponent(id)}${query}`, {signal: context.signal});
  }

  function renderReferenceComparisons(mode) {
    const reference = topologyReport.reference_comparisons;
    if (!reference || !mode) return;
    const preview = datasetPreview;
    const job = context.config.proposal_job_id;
    const get = options => preview ? fetchPreview(preview, mode, options)
      : request('proposals', {job_id: job, topology: mode, ...options});
    const priority = topologyReport.options.find(option => option.topology === mode)?.priority_comparison;
    if (priority) text(compare, `Priority comparison: ${reference.ligand} and ${priority.ligand}.`);
    const panel = document.createElement('details');
    panel.className = 'advanced';
    compare.append(panel);
    text(panel, 'Reference comparisons', 'summary');
    if (appliedDataset && !previewMode) text(panel, 'These comparisons describe the generated map before any edits.', 'small');
    text(panel, `Differences from ${reference.ligand}. Negative values indicate stronger ${reference.apparent_affinity ? 'apparent ' : ''}affinity.`, 'small');
    const body = document.createElement('div');
    panel.append(body);
    async function load(offset, navigation = false) {
      body.replaceChildren();
      body.setAttribute('aria-busy', 'true');
      text(body, 'Loading comparisons…');
      try {
        const {items, total} = await get({comparison_offset: offset});
        if (!body.isConnected || context.signal.aborted) return;
        body.replaceChildren();
        if (!total) {
          text(body, 'No other compounds are available to compare.');
          return;
        }
        const scroll = document.createElement('div');
        scroll.className = 'table-scroll';
        body.append(scroll);
        const table = document.createElement('table');
        table.className = 'data-table';
        table.setAttribute('aria-label', 'Reference comparisons');
        scroll.append(table);
        const heading = table.createTHead().insertRow();
        for (const label of ['Compound', `${reference.apparent_affinity ? 'Apparent' : 'Experimental'} ΔΔG (kcal/mol)`, 'Status', 'Mapping']) {
          const header = text(heading, label, 'th');
          header.scope = 'col';
        }
        const rows = table.createTBody();
        for (const item of items) {
          const row = rows.insertRow();
          text(row, `${item.ligand} (record ${item.record})`, 'td');
          text(row, item.experimental_ddg === '' ? 'No measured affinity' : Number(item.experimental_ddg).toFixed(2), 'td');
          text(row, item.priority === 'True' ? `Priority · ${item.status}` : item.status, 'td');
          const cell = row.insertCell();
          if (item.edge_id) button('View mapping', () => void work('Opening atom mapping…', async () => {
            const mapping = await get({edge_id: item.edge_id});
            if (body.isConnected && !context.signal.aborted) {
              mappingViewer.open(mapping.edge, mapping.first, mapping.second, mapping.source_name, mapping.target_name);
              status.textContent = 'Viewing the recorded atom mapping.';
            }
          }), cell);
        }
        const page = text(body, `Comparisons ${offset + 1}–${offset + items.length} of ${total}`);
        page.tabIndex = -1;
        if (offset || total > items.length) {
          button('Previous', () => void load(Math.max(0, offset - 50), true), body).disabled = offset === 0;
          button('Next', () => void load(offset + 50, true), body).disabled = offset + items.length >= total;
        }
        if (navigation) page.focus();
      } catch (error) {
        if (body.isConnected && !context.signal.aborted) {
          body.replaceChildren();
          text(body, error.message || 'Reference comparisons are unavailable.');
          button('Retry', () => void load(offset), body);
        }
      } finally {
        body.removeAttribute('aria-busy');
      }
    }
    panel.addEventListener('toggle', () => {
      if (panel.open && !body.hasChildNodes()) void load(0);
    });
  }

  async function generateDatasetPreview(previous = null) {
    const payload = datasetInputs();
    if (payload.prioritize_reference_analogue && !payload.reference?.trim()) {
      throw new Error('Enter a reference compound in Inputs to prioritize a close analogue.');
    }
    const basis = JSON.stringify(payload);
    try {
      const {preview_id: id} = previous || await request('dataset-preview', payload);
      rememberPreview({preview_id: id, basis});
      let result = await fetchPreview(id);
      while (result.status === 'running' && !context.signal.aborted) {
        await new Promise(resolve => setTimeout(resolve, 1000));
        if (context.signal.aborted) return;
        result = await fetchPreview(id);
      }
      if (context.signal.aborted || basis !== JSON.stringify(datasetInputs())) return;
      resetComparison();
      datasetPreview = id;
      topologyReport = result.report;
      const preferred = result.report.selected;
      if (preferred && !appliedDataset) {
        const candidate = await fetchPreview(id, preferred);
        if (context.signal.aborted || basis !== JSON.stringify(datasetInputs())) return;
        previews.set(preferred, candidate);
        previewMode = preferred;
      }
      renderCompare();
      status.textContent = preferred
        ? 'Review the validation maps and apply one to your network.'
        : 'No validation map is available. Review the mapping and affinity settings in Inputs.';
    } catch (error) {
      if (!context.signal.aborted) rememberPreview(null);
      throw error;
    }
  }

  function renderCompare() {
    compare.replaceChildren();
    renderConnections();
    const dataset = Boolean(context.config.validation_sdf && !attachedBundle);
    build.hidden = dataset;
    fields.hidden = dataset;
    const active = previews.get(previewMode);
    graphHost.hidden = dataset && !active && !appliedDataset;
    search.hidden = filter.hidden = dataset && !appliedDataset;
    save.hidden = dataset && !appliedDataset;
    showNetworkPreview(active);
    build.disabled = Boolean(active) || Boolean(attachmentError);
    save.disabled = busy || !dirty || Boolean(active) || staleDataset();
    if (attachmentError) {
      text(compare, attachmentError);
      button('Back to Inputs', () => context.goToInputs(), compare);
      return;
    }
    if (dataset && !datasetPreview) {
      const topology = context.config.validation_topology ?? context.config.planning_mode ?? 'automatic';
      const labels = {star: 'Star', spanning_tree: 'Minimal spanning tree', redundant: 'Minimal redundant', lomap: 'LOMAP'};
      text(compare, labels[topology] ? `Plan a ${labels[topology]} validation map` : 'Compare validation maps', 'h3');
      const description = topology === 'star'
        ? 'Compound selection is limited to direct, eligible hub mappings. The report shows affinity coverage and any shortfall.'
        : labels[topology]
          ? 'The planner selects compounds for this topology and reports affinity coverage.'
          : 'The planner compares four topologies and reports which affinity bins each one can cover.';
      text(compare, description);
      if (staleDataset()) text(compare, 'The inputs changed. Generate and use an updated map before saving.');
      if ((!appliedDataset && dirty) || context.config.network_bundle || context.config.input_networks?.length) {
        text(compare, 'A structure-based network is still attached to this draft.');
        button('Start a fresh dataset plan', () => {
          if (dirty && !window.confirm('Discard unsaved edits from the current network draft?')) return;
          editor.clearNetwork();
          appliedDataset = null;
          setDirty(false);
          resetComparison();
          context.onChange({network_bundle:null, input_networks:[], ligand_sdfs:[], proposal_job_id:null, manual_pairs:[],
                            operation_mode:'plan', planning_mode:'automatic'});
          renderCompare();
        }, compare);
      } else {
        button('Generate validation map', () => void work('Selecting compounds and scoring atom mappings…',
          () => generateDatasetPreview()), compare, true);
      }
      return;
    }
    const current = editor.getNetwork();
    if (!topologyReport) {
      if (!current || current.nodes.length < 2) return;
      const controls = document.createElement('div');
      controls.className = 'network-editor-toolbar';
      compare.append(controls);
      button('Compare topologies', () => void work('Checking alternative transformations…', compareInEditor), controls);
      const hubLabel = document.createElement('label');
      hubLabel.textContent = 'Star hub';
      const hubSelect = document.createElement('select');
      hubSelect.add(new Option('Use reference or automatic hub', ''));
      for (const node of current.nodes) hubSelect.add(new Option(node.display_name, node.ligand_id));
      hubSelect.value = current.nodes.some(node => node.ligand_id === comparisonHub) ? comparisonHub : '';
      comparisonHub = hubSelect.value;
      hubSelect.onchange = () => { comparisonHub = hubSelect.value; };
      hubLabel.append(hubSelect);
      controls.append(hubLabel);
      return;
    }
    const requested = (publishedComparison || datasetPreview) && topologyReport.requested_topology !== 'automatic'
      ? topologyReport.requested_topology : null;
    text(compare, requested ? 'Planned validation map' : datasetPreview ? 'Validation map options' : 'Compare topologies', 'h3');
    if (datasetPreview) text(compare, 'Preview a map, choose Use this map, then save the network before continuing.');
    if (topologyReport.eligible_records > topologyReport.candidate_records) {
      text(compare, `Mapped a shortlist of ${topologyReport.candidate_records} from ${topologyReport.eligible_records} eligible poses. Coverage reflects that search.`, 'small');
    }
    const cards = document.createElement('div');
    cards.className = 'rbfe-proposal-cards';
    const groupsAtCutoff = topologyReport.components;
    if (groupsAtCutoff?.length > 1 || topologyReport.connecting_score != null) {
      const explanation = document.createElement('div');
      explanation.className = 'rbfe-comparison-explanation';
      const cutoff = topologyReport.minimum_score.toFixed(2);
      const connected = groupsAtCutoff.filter(group => group.length > 1);
      const isolated = groupsAtCutoff.filter(group => group.length === 1).flat();
      if (topologyReport.previewing_weaker_mappings) {
        text(explanation, `Preview includes mappings down to ${topologyReport.connecting_score.toFixed(3)}. Dashed edges below ${cutoff} require approval.`);
        button('Preview approved mappings only', () => void work('Comparing approved mappings…', () => compareInEditor()), explanation);
      } else {
        if (groupsAtCutoff.length > 1) {
          text(explanation, `At cutoff ${cutoff}: ${connected.map(group => group.length).join(' + ') || '0'} connected ligands${isolated.length ? ' · isolated: ' + isolated.join(', ') : ''}.`);
        } else {
          text(explanation, 'Reviewed mappings connect the network. Additional spokes are available for a star preview.');
        }
        if (topologyReport.connecting_score != null) {
          const score = topologyReport.connecting_score.toFixed(3);
          button(`Preview weaker links (down to ${score})`, () => void work(
            'Comparing with weaker links…', () => compareInEditor(true)
          ), explanation);
        } else {
          text(explanation, 'The tested mappings cannot connect these groups. Compare them separately or review potential intermediates.', 'small');
        }
      }
      compare.append(explanation);
    }
    compare.append(cards);
    if (current) {
      const currentCard = button('Current network', () => {
        previewMode = null;
        renderCompare();
        compare.querySelector('[aria-pressed="true"]')?.focus();
        status.textContent = 'Current network.';
      }, cards);
      currentCard.className = 'backend-card rbfe-proposal-card';
      currentCard.setAttribute('aria-pressed', String(previewMode === null));
      text(currentCard, `${current.nodes.length} ligands · ${current.edges.length} edges`, 'small');
    }
    for (const option of topologyReport.options) {
      const label = option.label + (option.topology === requested ? ' · Requested'
        : option.topology === topologyReport.recommended ? ' · Recommended' : '');
      const show = () => {
        previewMode = option.topology;
        renderCompare();
        status.textContent = option.artifact || previews.has(option.topology)
          ? 'Previewing a map. Choose Use this map to keep it.'
          : 'This option has no usable map. Review the comparison evidence.';
      };
      const card = button(label, () => {
        if (previews.has(option.topology) || !option.artifact) {
          show();
          compare.querySelector('[aria-pressed="true"]')?.focus();
        } else void work('Opening topology preview…', async () => {
          const candidate = datasetPreview ? await fetchPreview(datasetPreview, option.topology)
            : await request('proposals', {job_id: context.config.proposal_job_id, topology: option.topology});
          previews.set(option.topology, candidate);
          show();
          requestAnimationFrame(() => {
            if (!context.signal.aborted) compare.querySelector('[aria-pressed="true"]')?.focus();
          });
        });
      }, cards);
      card.className = 'backend-card rbfe-proposal-card';
      card.setAttribute('aria-pressed', String(option.topology === previewMode));
      const available = previews.has(option.topology) || Boolean(option.artifact);
      card.disabled = !available && !topologyReport.reference_comparisons;
      const mapped = option.mapped_ligands ?? option.ligands;
      const groups = option.mapped_components > 1 ? ` · ${option.mapped_components} groups` : '';
      text(card, available ? `${mapped}/${option.ligands} mapped · ${option.transformations} edges${groups}` : 'Unavailable', 'small');
      if (!available && option.warnings.length) text(card, option.warnings[0], 'small');
    }
    const info = topologyReport.options.find(option => option.topology === previewMode);
    const candidate = previews.get(previewMode);
    if (!publishedComparison && !datasetPreview) {
      button('Change star hub or recompare', () => {
        previewMode = null;
        topologyReport = null;
        renderCompare();
        compare.querySelector('button')?.focus();
      }, compare);
    }
    if (datasetPreview) {
      button('Regenerate validation maps', () => void work('Selecting compounds and scoring atom mappings…',
        () => generateDatasetPreview()), compare);
    }
    if (topologyReport.reference_comparisons) {
      const mode = previewMode || (appliedDataset && current?.topology)
        || topologyReport.selected || topologyReport.options[0]?.topology;
      renderReferenceComparisons(mode);
    }
    if (!info || !candidate) {
      if (info && topologyReport.reference_comparisons) {
        info.warnings.forEach(warning => text(compare, warning, 'small'));
      }
      return;
    }
    const details = document.createElement('div');
    details.className = 'rbfe-proposal-detail rbfe-proposal-detail-inline';
    compare.append(details);
    const description = document.createElement('div');
    details.append(description);
    text(description, info.label, 'h4');
    if (info.star_hub) text(description, `Hub: ${info.star_hub}`, 'small');
    if (info.topology === topologyReport.recommended && info.topology !== requested) {
      text(description, Object.keys(info.available_bins || {}).length
        ? 'Recommended for affinity coverage, closure cycles, mapping strength and cost.'
        : 'Recommended for closure cycles, mapping strength and cost.', 'small');
    }
    const repeats = Number(context.config.settings_overrides?.protocol_repeats) || 3;
    text(description, `${2 * repeats * info.transformations} sampling tasks · weakest mapping ${info.weakest_score.toFixed(2)} · ${info.cycle_coverage} ligands on a closure cycle`);
    if (Object.keys(info.available_bins || {}).length) {
      text(description, 'Affinity coverage · strongest to weakest', 'strong');
      const bins = document.createElement('div');
      bins.className = 'rbfe-bin-coverage';
      for (const [index, count] of Object.entries(info.available_bins)) {
        const row = document.createElement('div');
        const selected = info.bins[index] || 0;
        text(row, `Bin ${Number(index) + 1}`, 'span');
        const meter = document.createElement('meter');
        meter.max = Math.max(1, count);
        meter.value = selected;
        meter.setAttribute('aria-label', `Bin ${Number(index) + 1}: ${selected} of ${count} selected`);
        row.append(meter);
        text(row, count ? `${selected} / ${count}` : 'Empty', 'span');
        bins.append(row);
      }
      description.append(bins);
    }
    info.warnings.forEach(warning => text(description, warning, 'small'));
    const previous = editor.getNetwork();
    const difference = (key, id) => {
      const a = new Set(previous?.[key].map(item => item[id]) || []);
      const b = new Set(candidate.network[key].map(item => item[id]));
      return [ [...b].filter(value => !a.has(value)).length, [...a].filter(value => !b.has(value)).length ];
    };
    const ligands = difference('nodes', 'ligand_id'), edges = difference('edges', 'edge_id');
    text(description, `Changes: +${ligands[0]} / −${ligands[1]} ligands, +${edges[0]} / −${edges[1]} transformations.`);
    const applied = previous?.topology === previewMode && ![...ligands,...edges].some(Boolean);
    const apply = button(applied ? 'Applied to network' : datasetPreview ? 'Use this map' : 'Apply topology', () => {
      if (dirty && !window.confirm('Replace the current unsaved network edits with this topology?')) return;
      const copy = {network: structuredClone(previewCanvas.getNetwork())};
      previewMode = null;
      if (datasetPreview) appliedDataset = JSON.stringify(datasetInputs());
      setNetwork(copy, true);
      if (!datasetPreview) comparisonBasis = comparisonKey(copy.network);
      reviewingWeak = pendingWeak(copy.network).length > 0;
      status.textContent = info.unreviewed_weak
        ? 'Topology applied. Review the listed weak mappings before saving.'
        : info.mapped_components > 1 || info.mapped_ligands < info.ligands
          ? 'Topology applied. Select the components to run before saving.'
          : 'Topology applied. Review and save the network before continuing.';
      renderCompare();
      if (reviewingWeak) focusConnectionReview();
    }, description, true);
    apply.disabled = applied;
  }

  const controls = [];
  const options = document.createElement('details');
  text(options, 'Network options', 'summary');
  const planningLabel = document.createElement('label');
  planningLabel.textContent = 'Build behavior';
  const planningSelect = document.createElement('select');
  planningSelect.add(new Option('Automatic connections', 'automatic'));
  planningSelect.add(new Option('Manual connections', 'manual'));
  planningSelect.value = context.config.planning_mode === 'manual' ? 'manual' : 'automatic';
  planningSelect.onchange = () => context.onChange({planning_mode: planningSelect.value});
  planningLabel.append(planningSelect);
  options.append(planningLabel);
  for (const [key, title] of [['allow_charge_change', 'Allow corrected ±1 charge changes'],
                             ['minimum_mapping_score', 'Minimum automatic mapping score']]) {
    const container = document.createElement('div');
    options.append(container);
    controls.push(context.mountField(container, [key], {
      title,
      onChange(value) {
        context.onChange({[key]: value});
        const network = editor.getNetwork();
        if (network && key === 'allow_charge_change') editor.updateNetwork({...network, allow_charge_change: !!value});
        if (network && key === 'minimum_mapping_score') editor.updateNetwork({...network, minimum_score: value ?? 0.4});
      },
    }));
  }
  fields.append(options);
  const editor = buildNetworkCanvas({
    hostManaged: true, fullscreenTarget: root, inspect: inspector, directed: true,
    filter(node) {
      return (filter.value === '' || groups[Number(filter.value)]?.includes(node.ligand_id))
        && node.display_name.toLowerCase().includes(search.value.toLowerCase());
    },
    onChange(network) {
      if (loading) return;
      const ids = new Set(network.nodes.map(node => node.ligand_id));
      if (network.reference_id && !ids.has(network.reference_id)) {
        network.reference_id = network.reference_dg = null;
      }
      recalculate(network);
      setDirty(true);
      if (comparisonBasis && comparisonBasis !== comparisonKey(network)) {
        resetComparison();
        renderCompare();
      } else renderConnections();
      inspect();
    },
    onSelect(ids, edge) {
      if (ids.join() !== selection.join() || edge !== selectedEdge) {
        choices = [];
        routes = [];
      }
      selection = ids;
      selectedEdge = edge;
      inspect();
    },
    scoreEdge: pair => request('mappings', pair),
    chooseMapping(payload) {
      choices = payload.choices;
      status.textContent = choices.length ? 'Choose a mapping.' : 'No viable direct mapping.';
      inspect();
    },
  });
  graphHost.append(editor.root);
  root.append(toolbar, fields, status, connections, compare, graphHost);
  const mappingViewer = createMappingViewer(root);
  host.replaceChildren(root);
  renderCompare();
  async function loadReview() {
    const bundle = context.config.network_bundle;
    if (!dirty && bundle) {
      try {
        const saved = await request('open', {network_bundle: bundle});
        if (context.signal.aborted || context.config.network_bundle !== bundle) return;
        attachedBundle = bundle;
        setNetwork(saved, false);
        status.textContent = 'Saved network opened.';
      } catch (error) {
        if (context.signal.aborted) return;
        attachmentError = error.message || 'The saved network could not be opened.';
        renderCompare();
        throw error;
      }
    }
    if (context.config.proposal_job_id) {
      topologyReport = await request('proposals', {job_id: context.config.proposal_job_id});
      publishedComparison = true;
    }
    renderCompare();
  }
  try {
    const previous = JSON.parse(localStorage.getItem(storageKey) || 'null');
    const basis = JSON.stringify(datasetInputs());
    if (previous?.network && (!previous.inputBasis || previous.inputBasis === sourceBasis())) {
      appliedDataset = previous.appliedDataset || null;
      setNetwork(previous, true);
      reviewSelection = previous.reviewSelection;
      renderCompare();
      inspect();
    } else if (previous?.network) {
      setDirty(false);
    }
    const inProgress = JSON.parse(sessionStorage.getItem(previewKey) || 'null');
    if (context.config.validation_sdf && inProgress?.basis === basis) {
      void work('Opening validation maps…', () => generateDatasetPreview(inProgress));
    } else if (context.config.proposal_job_id || (!dirty && context.config.network_bundle && !context.config.validation_sdf)) {
      void work('Opening reviewed network…', loadReview);
    }
  } catch { /* A corrupt browser draft has no scientific effect. */ }
  return {
    update(next) {
      const refresh = Boolean(next.config.validation_sdf) !== Boolean(context.config.validation_sdf)
        || (next.config.validation_sdf && (
          next.config.network_bundle !== context.config.network_bundle
          || JSON.stringify(datasetInputs(next.config)) !== JSON.stringify(datasetInputs())
        ));
      context = next;
      controls.forEach(control => control.update());
      if (refresh) {
        if (datasetPreview || appliedDataset) {
          resetComparison();
          rememberPreview(null);
        }
        renderCompare();
      }
    },
    dispose() {
      mappingViewer.dispose();
      previewCanvas?.dispose();
      controls.forEach(control => control.dispose());
      editor.dispose();
      host.replaceChildren();
    },
  };
}
