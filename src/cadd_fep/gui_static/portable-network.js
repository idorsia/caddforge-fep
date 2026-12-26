/** A scoped projection of the producer's network. The parent owns save and cancel. */
export function mount(root, {state, signal, onChange}) {
  const style = document.createElement("style");
  style.textContent = `
    * { box-sizing:border-box }
    main { max-width:68rem; margin:auto; overflow-wrap:anywhere; color:#18344a }
    h2,p { margin:0 0 .6rem } h2 { font-size:1.2rem }
    small { display:block; color:#445f73 }
    section { margin:1rem 0 }
    .poses { display:grid; grid-template-columns:repeat(auto-fit,minmax(min(100%,12rem),1fr));gap:.65rem }
    article, .pair { border:1px solid #a0b4c4;border-radius:.55rem;padding:.75rem }
    .pair { display:flex;gap:.75rem;margin:.45rem 0;align-items:flex-start }
    .pair:has(:checked) { background:#edf9f6;border-color:#247669 }
    input { width:1.25rem;height:1.25rem;flex:none;accent-color:#067565 }
    summary,label { cursor:pointer } summary { padding:.3rem 0 }
    img { display:block;width:100%;max-width:13rem;margin:auto;background:white;border-radius:.35rem }
    [role=alert] { color:#982d12;font-weight:600 } strong { font-weight:650 }
    @media(prefers-color-scheme:dark){
      main { color:#e1edf7 } small { color:#b7ccde }
      .pair:has(:checked){background:#123e3a;border-color:#5ac5b4}
      [role=alert] { color:#ffa895 }
    }`;
  root.append(style);
  function add(parent, tag, text) {
    const el = document.createElement(tag);
    if (text !== undefined) el.textContent = text;
    parent.append(el);
    return el;
  }
  add(root, "h2", state.protocol + " network");
  add(root, "p", state.frozen ? "Sampling run. Saving confirms all retained transformations. Start a new plan to change them." : "Select the transformations to retain. Save the network before returning to review. Planning does not run simulations.");
  const hashes = add(root, "details");
  add(hashes, "summary", "Prepared input checksums");
  for (const key of state.frozen ? ["network"] : ["receptor","ligands"]) add(hashes, "small", key + " SHA-256 · " + state[key]);
  const labels = new Map();
  const nodes = add(root, "section");
  nodes.className = "poses";
  for (const node of state.nodes) {
    const card = add(nodes,"article");
    const label = node.record + " · " + node.label;
    labels.set(node.id, label);
    add(card,"strong",label);
    if (node.diagram) {
      const image = add(card,"img");
      image.alt = node.smiles;
      image.src = "data:image/png;base64," + node.diagram;
    }
    add(card, "small", "Charge " + node.charge + " · " + node.smiles);
    add(card, "small", node.id);
  }
  const count = add(root,"strong");
  count.setAttribute("role","status");
  const warning = add(root,"p");
  warning.setAttribute("role","alert");
  const boxes = new Map();
  function connected(selected) {
    const groups = new Map(state.nodes.map(n=>[n.id,n.id]));
    for (const edge of state.edges) {
      if (!selected.has(edge.id)) continue;
      const from = groups.get(edge.source), to = groups.get(edge.target);
      if (from !== to) for (const [node,group] of groups) {
        if (group === from) groups.set(node,to);
      }
    }
    return state.edges.every(e=>groups.get(e.source) === groups.get(e.target));
  }
  function refresh(change) {
    const selected = state.edges.filter(e=>boxes.get(e.id).checked).map(e=>e.id);
    count.textContent = selected.length + " of " + state.edges.length + " transformations selected";
    warning.textContent = !selected.length ? "Select at least one transformation." :
      connected(new Set(selected)) ? "" : "Keep each component connected. Restore a transformation before saving.";
    if (change) onChange({...state, selected});
  }
  for (const edge of state.edges) {
    const row = add(root,"div");
    row.className = "pair";
    const box = add(row,"input");
    box.disabled = state.frozen;
    box.type = "checkbox";
    box.id = "edge-" + boxes.size;
    box.checked = state.selected.includes(edge.id);
    boxes.set(edge.id,box);
    box.addEventListener("change",()=>refresh(true),{signal});
    const text = add(row, "div");
    const label = add(text,"label", labels.get(edge.source) + " → " + labels.get(edge.target));
    label.htmlFor = box.id;
    add(text,"small",edge.id);
    if (edge.score != null) add(text,"small","Mapping score " + Number(edge.score).toFixed(4));
    if (edge.weak) add(text,"strong","Below threshold. Selecting this edge accepts its weak mapping.");
    if (edge.mapping.length) {
      const detail = add(text,"details");
      add(detail,"summary",edge.mapping.length + " mapped atoms");
      add(detail,"small","Zero-based atom indices · " + edge.mapping.map(pair=>pair.join(" → ")).join(", "));
    }
  }
  refresh(false);
  return {dispose(){root.replaceChildren()}};
}
