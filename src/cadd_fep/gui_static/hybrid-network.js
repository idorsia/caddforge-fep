/** Interactive hybrid RBFE editor using the shared FEP network canvas. */
import { buildCanvasEditor } from './rbfe-network.js';
import { createMappingViewer } from './rbfe-mapping-view.js';

const endpoint = '/api/v1/ext/fep/rbfe/network';

export function mount(host, initial) {
  let context = initial;
  let busy = false, loading = false, dirty = false;
  let selection = [], selectedEdge = null, choices = [], routes = [];
  let groups = [], reviewSelection = null;
  let topologyReport = null, previewMode = null;
  const previews = new Map();
  const similarities = new Map();
  const storageKey = `caddforge:hybrid-rbfe:${window.__BASE_PATH__ || ''}:${initial.draftId}`;
  const root = document.createElement('div');
  root.className = 'network-editor';
  const toolbar = document.createElement('div');
  toolbar.className = 'network-editor-toolbar';
  const compare = document.createElement('section');
  compare.className = 'rbfe-proposals';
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
    planning_mode: context.config.planning_mode === 'manual' ? 'manual' : 'automatic',
  });

  const build = button('Build or extend', () => void work('Planning candidate edges…', async () => {
    const network = editor.getNetwork();
    if (context.config.validation_sdf) throw new Error('Continue to Review to plan from the affinity dataset.');
    const next = await request('plan', {...inputs(), draft: network || null});
    setNetwork(next, true);
    status.textContent = network ? 'Review the updated network.' : 'Review the proposed network.';
  }));
  const open = button('Open saved network', () => void work('Opening network…', async () => {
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
                      input_networks: [], cofactor_sdfs: [], operation_mode: 'run', compare_topologies: false});
    setDirty(false);
    status.textContent = 'Reviewed network saved.';
  }), toolbar, true);
  save.disabled = true;
  toolbar.append(search, filter);
  search.oninput = filter.onchange = () => editor.refresh();

  function drawPreview(network, container) {
    const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    svg.setAttribute('viewBox', '0 0 480 235');
    svg.setAttribute('aria-label', 'Schematic preview of the candidate connections');
    svg.setAttribute('role', 'img');
    const points = new Map();
    const degree = new Map(network.nodes.map(node => [node.ligand_id, 0]));
    for (const edge of network.edges) {
      degree.set(edge.source_id, degree.get(edge.source_id) + 1);
      degree.set(edge.target_id, degree.get(edge.target_id) + 1);
    }
    const ids = [...degree.keys()].sort((a,b) => degree.get(b)-degree.get(a) || a.localeCompare(b));
    if (network.topology === 'star') points.set(ids.shift(), [240, 117]);
    ids.forEach((id,i) => {
      const theta = 2 * Math.PI * i / ids.length - Math.PI / 2;
      points.set(id, [240 + 209 * Math.cos(theta), 117 + 94 * Math.sin(theta)]);
    });
    const shape = (tag, attrs) => {
      const element = document.createElementNS(svg.namespaceURI, tag);
      Object.entries(attrs).forEach(([key,value]) => element.setAttribute(key, value));
      svg.append(element);
    };
    for (const edge of network.edges) {
      const [x1,y1] = points.get(edge.source_id), [x2,y2] = points.get(edge.target_id);
      shape('line', {x1,y1,x2,y2,stroke:'var(--line)', 'stroke-width': 1.6});
    }
    for (const [id,[cx,cy]] of points) {
      shape('circle', {cx,cy,r:id === network.reference_id ? 6 : 4,fill:id === network.reference_id ? 'var(--accent)' : 'var(--blue)'});
    }
    container.append(svg);
  }

  function renderCompare() {
    compare.replaceChildren();
    const dataset = Boolean(context.config.validation_sdf);
    build.hidden = open.hidden = dataset;
    fields.hidden = dataset;
    graphHost.hidden = dataset;
    search.hidden = filter.hidden = dataset;
    save.hidden = dataset;
    if (dataset) {
      text(compare, 'Compare validation maps', 'h3');
      text(compare, 'The planning job compares four topologies and reports which affinity bins it can cover. Continue to Review to submit planning only.');
      if (dirty || context.config.network_bundle || context.config.input_networks?.length) {
        text(compare, 'A structure-based network is still attached to this draft.');
        button('Start a fresh dataset plan', () => {
          if (dirty && !window.confirm('Discard unsaved edits from the current network draft?')) return;
          editor.clearNetwork();
          setDirty(false);
          topologyReport = null;
          previewMode = null;
          previews.clear();
          context.onChange({network_bundle:null, input_networks:[], ligand_sdfs:[], proposal_job_id:null, manual_pairs:[],
                            operation_mode:'plan', planning_mode:'automatic'});
          renderCompare();
        }, compare);
      }
      return;
    }
    if (!topologyReport) {
      const planning = context.config.compare_topologies;
      const reviewTopologyPlan = () => {
        if (dirty) {
          status.textContent = 'Save your edits before planning alternative topologies.';
          save.focus();
          return;
        }
        const patch = {compare_topologies: true, operation_mode: 'plan'};
        if (context.reviewDraft) {
          context.reviewDraft(patch);
        } else {
          context.onChange(patch);
          status.textContent = 'Topology comparison is ready. Select Review, then submit the planning job.';
        }
      };
      button(planning ? 'Review topology plan' : 'Compare topologies', reviewTopologyPlan, compare);
      if (planning) {
        button('Return to calculation setup', () => {
          context.onChange({compare_topologies: false, operation_mode: 'run'});
          status.textContent = 'Continue setting up the calculation.';
        }, compare);
        text(compare, 'Planning only · four candidate topologies');
        fieldControls(compare);
      }
      return;
    }
    text(compare, 'Compare topologies', 'h3');
    if (topologyReport.eligible_records > topologyReport.candidate_records) {
      text(compare, `Mapped a shortlist of ${topologyReport.candidate_records} from ${topologyReport.eligible_records} eligible poses. Coverage reflects that search.`, 'small');
    }
    const cards = document.createElement('div');
    cards.className = 'rbfe-proposal-cards';
    compare.append(cards);
    for (const option of topologyReport.options) {
      const label = option.label + (option.topology === topologyReport.recommended ? ' · Recommended' : '');
      const card = button(label, () => void work('Opening topology preview…', async () => {
        previewMode = option.topology;
        if (!previews.has(previewMode)) {
          previews.set(previewMode, await request('proposals', {job_id: context.config.proposal_job_id, topology: previewMode}));
        }
        renderCompare();
        requestAnimationFrame(() => {
          if (!context.signal.aborted) compare.querySelector('[aria-pressed="true"]')?.focus();
        });
        status.textContent = 'Preview only. Apply this topology to edit it.';
      }), cards);
      card.className = 'backend-card rbfe-proposal-card';
      card.setAttribute('aria-pressed', String(option.topology === previewMode));
      card.disabled = !option.artifact;
      text(card, option.artifact ? `${option.ligands} ligands · ${option.transformations} edges` : 'Unavailable', 'small');
      if (!option.artifact && option.warnings.length) text(card, option.warnings[0], 'small');
    }
    const info = topologyReport.options.find(option => option.topology === previewMode);
    const candidate = previews.get(previewMode);
    if (!info || !candidate) return;
    const details = document.createElement('div');
    details.className = 'rbfe-proposal-detail';
    compare.append(details);
    drawPreview(candidate.network, details);
    const description = document.createElement('div');
    details.append(description);
    text(description, info.label, 'h4');
    if (info.topology === topologyReport.recommended) {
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
    const apply = button(applied ? 'Applied to network' : 'Apply topology', () => {
      if (dirty && !window.confirm('Replace the current unsaved network edits with this topology?')) return;
      const copy = structuredClone(candidate);
      const positions = new Map(previous?.nodes.map(node => [node.ligand_id, node]) || []);
      for (const node of copy.network.nodes) {
        const prior = positions.get(node.ligand_id);
        if (prior) [node.layout_x, node.layout_y] = [prior.layout_x, prior.layout_y];
      }
      setNetwork(copy, true);
      status.textContent = 'Topology applied. Review and save the network before continuing.';
      renderCompare();
    }, description, true);
    apply.disabled = applied;
  }

  function fieldControls(container) {
    for (const [key, label] of [['reference','Reference ligand name or ID'], ['star_hub','Star hub override']]) {
      const wrapper = document.createElement('label');
      wrapper.textContent = label;
      const input = document.createElement('input');
      input.type = 'text';
      input.value = context.config[key] || '';
      input.onchange = () => context.onChange({[key]: input.value || null});
      wrapper.append(input);
      container.append(wrapper);
    }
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
  for (const [key, title] of [['network_bundle', 'Saved network'],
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
    request(_url, options) { return request('mappings', JSON.parse(options.body)); },
    chooseMapping(payload) {
      choices = payload.choices;
      status.textContent = choices.length ? 'Choose a mapping.' : 'No viable direct mapping.';
      inspect();
    },
  });
  graphHost.append(editor.root);
  root.append(toolbar, fields, status, compare, graphHost);
  const mappingViewer = createMappingViewer(root);
  host.replaceChildren(root);
  renderCompare();
  async function loadReview() {
    if (context.config.proposal_job_id) {
      topologyReport = await request('proposals', {job_id: context.config.proposal_job_id});
      previewMode = topologyReport.selected || topologyReport.recommended;
      if (previewMode) {
        previews.set(previewMode, await request('proposals', {job_id: context.config.proposal_job_id, topology: previewMode}));
      }
      renderCompare();
    }
    if (!dirty && context.config.network_bundle) {
      setNetwork(await request('open', inputs()), false);
      if (topologyReport) renderCompare();
    }
  }
  try {
    const previous = JSON.parse(localStorage.getItem(storageKey) || 'null');
    if (previous?.network) {
      setNetwork(previous, true);
      reviewSelection = previous.reviewSelection;
      inspect();
    }
    if (context.config.proposal_job_id || (!dirty && context.config.network_bundle)) {
      void work('Opening reviewed network…', loadReview);
    }
  } catch { /* A corrupt browser draft has no scientific effect. */ }
  return {
    update(next) {
      const refresh = Boolean(next.config.validation_sdf) !== Boolean(context.config.validation_sdf)
        || next.config.compare_topologies !== context.config.compare_topologies
        || (next.config.validation_sdf && next.config.network_bundle !== context.config.network_bundle);
      context = next;
      controls.forEach(control => control.update());
      if (refresh) renderCompare();
    },
    dispose() {
      mappingViewer.dispose();
      controls.forEach(control => control.dispose());
      editor.dispose();
      host.replaceChildren();
    },
  };
}
