/** RBFE's scientific editor inside the common job setup lifecycle. */
import { buildCanvasEditor } from './rbfe-network.js';
const endpoint = '/api/v1/ext/fep/openfe-rbfe-septop/network';
export function mount(host, initial) {
  const draftKey = `caddforge:rbfe-network-draft:${window.__BASE_PATH__||''}:${initial.draftId}`;
  let context = initial, payload = null, dirty = false, loading = false, initializing = false;
  const root = document.createElement('div'); root.className = 'network-editor';
  const toolbar = document.createElement('div'); toolbar.className = 'network-editor-toolbar';
  const status = document.createElement('div'); status.className = 'network-status'; status.setAttribute('role', 'status');
  const note = document.createElement('p'); note.className = 'muted small';
  note.textContent = 'Build from the inputs selected in the previous step, or load an existing network. Select two ligands to score and add a transformation. Save your reviewed network before continuing.';
  const stats = document.createElement('div'); stats.className = 'network-stats';
  const button = (text, fn, primary = false) => { const b = document.createElement('button'); b.type = 'button'; b.className = `btn ${primary ? 'primary' : ''}`; b.textContent = text; b.onclick = fn; toolbar.append(b); return b; };
  const setStatus = (text, tone = '') => { status.textContent = text; status.className = `network-status ${tone}`; };
  const setDirty = (value) => { if (value === dirty) return; dirty = value; context.setBusy(value); context.setDirty(value); save.disabled = !payload || !dirty; if (value) setStatus('Network has unsaved changes. Save the reviewed network to continue.'); };
  const request = async (url, options) => {
    context.setBusy(true); editor.root.inert=true;
    try{return await context.apiPost(endpoint + url.replace('/openfe-rbfe-septop/network', ''), {...options, signal:context.signal});}
    finally{context.setBusy(false);editor.root.inert=false;}
  };
  const editor = buildCanvasEditor({hostManaged:true, directed:true, fullscreenTarget:root, request, onChange:network => { if (initializing || !payload) return; setDirty(true); try{localStorage.setItem(draftKey,JSON.stringify({...payload,network}));}catch{} stats.textContent = `${network.nodes.length} ligands · ${network.edges.length} transformations`; }});
  const setNetwork = (next, committed) => { initializing = true; payload = next; editor.setNetwork(next); initializing = false; stats.textContent = `${next.network.nodes.length} ligands · ${next.network.edges.length} transformations`; setDirty(!committed); if(!committed){try{localStorage.setItem(draftKey,JSON.stringify(next));}catch{}} save.disabled = !dirty; };
  const run = async fn => { if (loading) return; loading = true; context.setBusy(true); build.disabled = true; load.disabled = true; extend.disabled=true; save.disabled=true; editor.root.inert=true; try { await fn(); } catch(error) { if (!context.signal.aborted) setStatus(error.message || String(error), 'error'); } finally { loading = false; context.setBusy(false); build.disabled = false; load.disabled = false; extend.disabled=false; save.disabled=!payload||!dirty; editor.root.inert=false; } };
  const formForInputs = () => {
    const c = context.config, form = new FormData();
    if (Array.isArray(c.complexes) && c.complexes.length) {
      form.set('input_mode','complexes');
      form.set('complex_entries',JSON.stringify(c.complexes.map(x=>({protein_mode:'path',protein_path:x.protein_pdb,ligand_mode:'path',ligand_path:x.ligand_sdf,ligand_index:x.ligand_index??0}))));
    } else {
      form.set('input_mode','shared'); form.set('protein_pdb_path',c.protein_pdb || ''); form.set('ligand_sdf_path',c.ligand_sdf || ''); form.set('ligand_sdf_paths',(c.ligand_sdfs || []).join('\n'));
      form.set('project_compound_ids',Array.isArray(c.project_compound_ids)?c.project_compound_ids.join('\n'):c.project_compound_ids || '');
    }
    return form;
  };
  const build = button('Build from selected inputs', () => void run(async () => { setStatus('Planning the ligand network…'); const next = await context.apiPost(endpoint+'/build',{body:formForInputs(),signal:context.signal}); setNetwork(next, false); setStatus('Network planned. Review transformations and save to use it in the job.'); }));
  const load = button('Load existing network', () => void run(async () => { const c=context.config, form=new FormData(); const key=c.existing_network_path?'existing_network_path':c.existing_network_bundle_path?'existing_network_bundle_path':null; if(!key)throw new Error('Select an existing network JSON or bundle in Inputs first.'); form.set('input_mode',key==='existing_network_path'?'existing_network':'existing_bundle'); form.set(key,c[key]); const next=await context.apiPost(endpoint+'/build',{body:form,signal:context.signal}); setNetwork(next,false); setStatus('Network loaded. Save a reviewed copy to retain your changes.'); }));
  const extend = button('Add ligands from Inputs', () => void run(async () => {
    if(!payload) throw new Error('Load a network first, then select additional structures in Inputs.');
    const form=formForInputs(); form.set('network_json',JSON.stringify(editor.getNetwork()));
    form.set('edge_records_path',payload.edge_records_path||'');
    setStatus('Planning connections for the additional ligands…');
    const next=await context.apiPost(endpoint+'/extend',{body:form,signal:context.signal});
    setNetwork(next,false); setStatus('Network extended. Review the connection report and save.');
  }));
  extend.title='Select the additional protein and ligand inputs in Inputs before extending.';
  const save = button('Save reviewed network', () => void run(async () => { if (!payload) return; setStatus('Validating and saving the reviewed network…'); const next=await context.apiPost(endpoint+'/save',{body:JSON.stringify({network:editor.getNetwork(),edge_records_path:payload.edge_records_path||''}),signal:context.signal}); setNetwork(next,true); try{localStorage.removeItem(draftKey);}catch{} context.onChange({ligand_sdf:null,ligand_sdfs:[],complexes:[],protein_pdb:null,existing_network_path:next.saved_path,existing_network_bundle_path:null,edge_records_path:next.edge_records_path||null}); setStatus('Reviewed network saved and attached to this job draft.','success'); }),true); save.disabled=true;
  root.append(note,toolbar,stats,editor.root,status); host.replaceChildren(root);
  try{const pending=JSON.parse(localStorage.getItem(draftKey)||'null');if(pending?.network)setNetwork(pending,false);}catch{}
  // Existing reviewed drafts are loaded explicitly, so server reads never run silently on mount.
  return { update(next) { context=next; }, dispose() { if(dirty)context.setBusy(false); editor.dispose(); host.replaceChildren(); } };
}
