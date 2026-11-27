/** Interactive hybrid RBFE editor using the shared FEP network canvas. */
import { buildCanvasEditor } from './rbfe-network.js';
import { createMappingViewer } from './rbfe-mapping-view.js';

const endpoint = '/api/v1/ext/fep/rbfe/network';

export function mount(host, initial) {
  let context = initial;
  let busy = false, loading = false, dirty = false;
  let selection = [], selectedEdge = null, choices = [], routes = [];
  let groups = [], reviewSelection = null;
  const similarities = new Map();
  const storageKey = `caddforge:hybrid-rbfe:${window.__BASE_PATH__ || ''}:${initial.draftId}`;
  const root = document.createElement('div');
  root.className = 'network-editor';
  const toolbar = document.createElement('div');
  toolbar.className = 'network-editor-toolbar';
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

  function setDirty(value) {
    dirty = value;
    context.setDirty(value);
    save.disabled = busy || !editor.getNetwork() || !dirty;
    try {
      if (value) localStorage.setItem(storageKey, JSON.stringify({
        network: editor.getNetwork(), reviewSelection,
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
    root.inert = true;
    status.textContent = label;
    try {
      await fn();
    } catch (error) {
      if (!context.signal.aborted) status.textContent = error.message || String(error);
    } finally {
      busy = false;
      root.inert = false;
      context.setBusy(false);
      save.disabled = !dirty;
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
        showSimilarity(
          network.nodes.find(node => node.ligand_id === edge.source_id),
          network.nodes.find(node => node.ligand_id === edge.target_id),
        );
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
        section.append(label, document.createElement('br'));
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
    planning_mode: context.config.planning_mode || 'automatic',
  });

  button('Build or extend', () => void work('Planning candidate edges…', async () => {
    const network = editor.getNetwork();
    const next = await request('plan', {...inputs(), draft: network || null});
    setNetwork(next, true);
    status.textContent = network ? 'Review the updated network.' : 'Review the proposed network.';
  }));
  button('Open saved network', () => void work('Opening network…', async () => {
    setNetwork(await request('open', inputs()), false);
    status.textContent = 'Network opened.';
  }));

  const save = button('Save network', () => void work('Validating network…', async () => {
    const network = {...editor.getNetwork()};
    if (groups.length > 1) {
      network.selected_edge_ids = network.edges.filter(edge =>
        reviewSelection?.includes(edge.source_id) && reviewSelection?.includes(edge.target_id)).map(edge => edge.edge_id);
      if (!network.selected_edge_ids.length) throw new Error('Select at least one connected component to run.');
    } else network.selected_edge_ids = null;
    const result = await request('save', network);
    context.onChange({network_bundle: result.path, protein_pdb: null, ligand_sdfs: [],
                      input_networks: [], cofactor_sdfs: []});
    setDirty(false);
    status.textContent = 'Reviewed network saved.';
  }), toolbar, true);
  save.disabled = true;
  toolbar.append(search, filter);
  search.oninput = filter.onchange = () => editor.refresh();

  const controls = [];
  const options = document.createElement('details');
  text(options, 'Network options', 'summary');
  for (const [key, title] of [['network_bundle', 'Saved network'], ['planning_mode', 'Planning mode'],
                             ['allow_charge_change', 'Allow corrected ±1 charge changes'],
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
  const editor = buildCanvasEditor({
    hostManaged: true, fullscreenTarget: root, inspect: inspector,
    filter(node) {
      return (filter.value === '' || groups[Number(filter.value)]?.includes(node.ligand_id))
        && node.display_name.toLowerCase().includes(search.value.toLowerCase());
    },
    onChange(network) {
      if (loading) return;
      recalculate(network);
      setDirty(true);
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
    request(_url, options) { return request('mappings', JSON.parse(options.body)); },
    chooseMapping(payload) {
      choices = payload.choices;
      status.textContent = choices.length ? 'Choose a mapping.' : 'No viable direct mapping.';
      inspect();
    },
  });
  graphHost.append(editor.root);
  root.append(toolbar, fields, status, graphHost);
  const mappingViewer = createMappingViewer(root);
  host.replaceChildren(root);
  try {
    const previous = JSON.parse(localStorage.getItem(storageKey) || 'null');
    if (previous?.network) {
      setNetwork(previous, true);
      reviewSelection = previous.reviewSelection;
      inspect();
    } else if (context.config.network_bundle) {
      void work('Opening reviewed network…', async () => setNetwork(await request('open', inputs()), false));
    }
  } catch { /* A corrupt browser draft has no scientific effect. */ }
  return {
    update(next) { context = next; controls.forEach(control => control.update()); },
    dispose() {
      mappingViewer.dispose();
      controls.forEach(control => control.dispose());
      editor.dispose();
      host.replaceChildren();
    },
  };
}
