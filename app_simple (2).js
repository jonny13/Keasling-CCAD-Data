console.log('[INIT] JSON Alignment build loading');

// -----------------------------
// State
// -----------------------------
const state = {
  stage: null,
  files: [],              // [{file, name, active}] - now built from JSON
  components: [],         // NGL Components
  sequences: [],          // strings (from JSON 'aa')
  scores: [],             // numbers (from JSON 'scores') in range [-1, 1]
  indexMaps: [],          // per component: PDB traversal index -> {chain,resi}
  alignmentMaps: [],      // per component: alignment pos -> PDB traversal index
  maxLen: 0,
  nameToIndex: new Map(), // canonical name -> index
  ranges: [],             // [{start,end}] ALIGNMENT POSITIONS, 1-based
  selecting: { active:false, start:-1, end:-1 },
  colorScales: [
    ['#d1d5db','#93c5fd','#60a5fa','#3b82f6','#1d4ed8'], // blue
    ['#d1d5db','#fde68a','#fbbf24','#f59e0b','#b45309'], // amber
    ['#d1d5db','#6ee7b7','#34d399','#10b981','#047857'], // green
    ['#d1d5db','#fda4af','#fb7185','#f43f5e','#9f1239'], // red
    ['#d1d5db','#c4b5fd','#a78bfa','#8b5cf6','#5b21b6'], // violet
    ['#d1d5db','#99f6e4','#5eead4','#14b8a6','#115e59'], // teal
    ['#d1d5db','#fbcfe8','#f472b6','#ec4899','#9d174d'], // pink
    ['#d1d5db','#fed7aa','#fdba74','#fb923c','#9a3412'], // orange
    ['#d1d5db','#bae6fd','#7dd3fc','#38bdf8','#075985'], // sky
    ['#d1D5db','#fde68a','#facc15','#eab308','#92400e'], // yellow
  ],
};

// FS Access (optional)
state.pdbHandleMap = null;  // Map<string, FileSystemFileHandle>
state.lazyFS = false;       // true when using FS Access (we load on toggle)
state.refIndex = null;      // first loaded entry becomes superpose reference

const ui = {
  jsonFileInput: document.getElementById('json-file-input'),
  pdbFileInput: document.getElementById('pdb-file-input'),
  btnLoadAlign: document.getElementById('btn-load-align'),
  btnRecenter: document.getElementById('btn-recenter'),
  btnClearAll: document.getElementById('btn-clear-all'),
  alignContainer: document.getElementById('align-container'),
  rangesInput: document.getElementById('ranges-input'),
  btnClearSelection: document.getElementById('btn-clear-selection'),
  treeContainer: document.getElementById('tree-container'),
  scoreCutoffInput: document.getElementById('score-cutoff-input'),
  btnSelectByScore: document.getElementById('btn-select-by-score'),
};

// -----------------------------
// Stage helpers
// -----------------------------
function ensureStage(){
  if(!state.stage){
    console.log('[ensureStage] Creating new NGL Stage');
    state.stage = new NGL.Stage('viewport', { backgroundColor: 'white' });
    window.addEventListener('resize', ()=> state.stage.handleResize());
  }
}

function addReps(comp, idx){
  const scale = state.colorScales[idx % state.colorScales.length];
  comp.addRepresentation('cartoon', { name: 'plddt_full', colorScheme: 'bfactor', colorScale: scale, colorDomain: [0,100], opacity: 0.95 });
  comp.addRepresentation('cartoon', { name: 'plddt_selected', visible:false, colorScheme: 'bfactor', colorScale: scale, colorDomain: [0,100], opacity: 1.0 });
  comp.addRepresentation('cartoon', { name: 'dim_rest', visible:false, color: 0xA0A0A0, opacity: 0.35 });
}
function setRepVisibility(comp, v){
  comp.reprList.find(r=>r.name==='plddt_full')?.setVisibility(!!v.full);
  comp.reprList.find(r=>r.name==='plddt_selected')?.setVisibility(!!v.sel);
  comp.reprList.find(r=>r.name==='dim_rest')?.setVisibility(!!v.dim);
}

// -----------------------------
// Load & align  (now supports File System Access folder loading)
// -----------------------------
ui.btnLoadAlign?.addEventListener('click', async ()=>{
  console.log('[LoadAlign] Button clicked.');
  const jsonFile = ui.jsonFileInput.files?.[0];

  if(!jsonFile) {
    alert('Please select a JSON alignment file.');
    return;
  }

  // 1) Parse JSON
  let jsonData;
  try {
    jsonData = JSON.parse(await jsonFile.text());
    if (!jsonData.entries || !jsonData.scores) {
      throw new Error("JSON format is incorrect. Missing 'entries' or 'scores'.");
    }
  } catch (e) {
    alert(`Error reading JSON file: ${e.message}`);
    console.error(e);
    return;
  }
  console.log(`[LoadAlign] Loaded JSON with ${jsonData.entries.length} entries.`);

  // 2) Decide where PDB/CIFs come from:
  //    A) file input (selected files or folder via webkitdirectory)  OR
  //    B) File System Access (pick a folder at runtime)
  let pdbFileMap = null;  // Map<string, File>  (non-lazy mode)
  state.pdbHandleMap = null;
  state.lazyFS = false;

  if (ui.pdbFileInput.files && ui.pdbFileInput.files.length > 0) {
    // A) Traditional file input (already selected)
    pdbFileMap = new Map();
    for (const f of ui.pdbFileInput.files) {
      const key = f.name.replace(/\.(pdb|cif)$/i, '');
      pdbFileMap.set(key, f);
    }
    console.log(`[LoadAlign] Using file input: ${pdbFileMap.size} files indexed.`);
  } else {
    // B) Try File System Access (prompt for a folder)
    try {
      const dirHandle = await pickLocalPDBDirectory();
      state.pdbHandleMap = await indexPDBHandlesByName(dirHandle);
      state.lazyFS = true;   // we will lazy-load on toggle
      console.log(`[LoadAlign] Using File System Access: ${state.pdbHandleMap.size} handles indexed.`);
    } catch (e) {
      alert('Please either select PDB/CIF files (or a folder) in the input, or allow folder access when prompted.');
      console.error(e);
      return;
    }
  }

  // 3) Reset stage + state
  ensureStage();
  state.stage.removeAllComponents();
  state.files = [];
  state.components = [];
  state.sequences = [];
  state.indexMaps = [];
  state.alignmentMaps = [];
  state.ranges = [];
  state.maxLen = 0;
  state.scores = jsonData.scores || [];
  state.refIndex = null;
  console.log('[LoadAlign] State reset.');

  // 4) Populate files + sequences (do NOT load yet in lazyFS mode)
  for (const entry of jsonData.entries) {
    const name = entry.name;
    let file = null, handle = null;

    if (!state.lazyFS) {
      file = pdbFileMap?.get(name) || null;
    } else {
      handle = state.pdbHandleMap?.get(name) || null;
    }

    // Start inactive in lazyFS (to avoid bulk load); else active if a file is present
    const active = state.lazyFS ? false : !!file;

    state.files.push({ name, file, handle, active, loaded: false });
    state.components.push(null);
    state.indexMaps.push([]);
    state.alignmentMaps.push(new Int32Array((entry.aa||'').length || (jsonData.scores?.length||0)).fill(-1));
    state.sequences.push(entry.aa || '');
  }

  state.maxLen = Math.max(...state.sequences.map(s=>s.length),0);
  console.log(`[LoadAlign] Prepared ${state.files.length} entries. maxLen=${state.maxLen}.`);

  // Build canonical name -> index map for robust lookup
  state.nameToIndex = new Map();
  state.files.forEach((f, i) => {
    const key = canonicalName(f?.name);
    if (key) state.nameToIndex.set(key, i);
  });
  console.log('[LoadAlign] nameToIndex entries:', state.nameToIndex.size);


  // 5) In lazyFS mode we *do not* bulk-load here; render UI and exit
  if (state.lazyFS) {
    console.log('[LoadAlign] Lazy FS mode: not loading structures yet. Use tree/labels to toggle and load on demand.');
    renderTree(jsonData.tree || '');
    renderAlignment();
    state.stage.autoView();
    return; // IMPORTANT
  }

  // 6) Non-lazy mode: load reference, then mobile
  // Pick the first entry with a file as reference
  let refComp = null; let refIdx = -1;
  for (let i = 0; i < state.files.length; i++) {
    const data = state.files[i];
    if (!data.file) {
      console.log(`[LoadAlign] Skipping ${data.name} (no file)`);
      continue;
    }
    console.log(`[LoadAlign] Loading reference: ${data.name}`);
    try {
      refComp = await state.stage.loadFile(data.file);
      refIdx = i;
      addReps(refComp, i);
      refComp.setVisibility(data.active);
      state.components[i] = refComp;

      const pdbSeq = getSeq(refComp);
      const alnSeq = state.sequences[i];
      state.indexMaps[i] = buildIndexMap(refComp);
      state.alignmentMaps[i] = mapAlignmentToPDB(pdbSeq, alnSeq);
      console.log(`[LoadAlign] REF ${data.name}: PDB=${pdbSeq.length}, ALN=${alnSeq.length}`);
      break;
    } catch (e) {
      console.error(`[LoadAlign] FAILED to load reference ${data.name}`, e);
    }
  }

  if (!refComp) {
    alert('Could not load any valid PDB/CIF as reference.');
    console.error('[LoadAlign] No valid reference component loaded. Aborting.');
    return;
  }

  console.log(`[LoadAlign] Reference loaded: ${state.files[refIdx].name}`);

  // Load & superpose the rest
  for (let i = 0; i < state.files.length; i++) {
    if (i === refIdx) continue;
    const data = state.files[i];
    if (!data.file) {
      console.log(`[LoadAlign] Skipping ${data.name} (no file)`);
      continue;
    }
    console.log(`[LoadAlign] Loading mobile: ${data.name}`);
    try {
      const comp = await state.stage.loadFile(data.file);
      try { comp.superpose(refComp, 'polymer and backbone', 'polymer and backbone'); }
      catch(e){ console.warn(`[LoadAlign] superpose failed for ${data.name}`, e); }
      addReps(comp, i);
      comp.setVisibility(data.active);
      state.components[i] = comp;

      const pdbSeq = getSeq(comp);
      const alnSeq = state.sequences[i];
      state.indexMaps[i] = buildIndexMap(comp);
      state.alignmentMaps[i] = mapAlignmentToPDB(pdbSeq, alnSeq);
      console.log(`[LoadAlign] MOB ${data.name}: PDB=${pdbSeq.length}, ALN=${alnSeq.length}`);
    } catch (e) {
      console.error(`[LoadAlign] FAILED to load mobile ${data.name}`, e);
    }
  }

  console.log('[LoadAlign] Done. Rendering…');
  state.stage.autoView();
  renderTree(jsonData.tree || '');
  renderAlignment();
});


ui.btnClearAll?.addEventListener('click', ()=>{
  console.log('[ClearAll] Clearing stage and state.');
  state.stage?.removeAllComponents();
  state.files = []; state.components=[]; state.sequences=[]; state.indexMaps=[]; state.alignmentMaps=[]; state.ranges=[]; state.maxLen=0; state.scores=[];
  ui.alignContainer.innerHTML='';
  ui.treeContainer.innerHTML = '';
});

ui.btnRecenter?.addEventListener('click', ()=> { console.log('[Recenter] Auto-viewing stage.'); state.stage?.autoView(); });

function getSeq(comp){ try{ return comp.structure.getSequence().join(''); }catch(_){ return ''; } }

// Build index map (PDB traversal index -> {chain,resi})
function buildIndexMap(comp){
  const map = [];
  const compName = comp.name || 'component';
  try{
    const s = comp.structure;
    if (!s) { console.warn(`[INDEXMAP] ${compName}: comp.structure is null.`); return []; }
    s.eachPolymer(polymer => { polymer.eachResidue(rp => { map.push({ chain: rp.chainname || '', resi: rp.resno }); }); });
    if (map.length === 0) console.warn(`[INDEXMAP] ${compName}: buildIndexMap found 0 residues.`);
    else console.log(`[INDEXMAP] ${compName}: built map with ${map.length} residues. First: ${map[0].chain}${map[0].resi}`);
  }catch(e){ console.error(`[INDEXMAP] ${compName}: buildIndexMap FAILED`, e); }
  return map;
}

// Map alignment (gapped) -> PDB traversal index (ungapped)
function mapAlignmentToPDB(pdbSeq, alnSeq) {
  const map = new Int32Array(alnSeq.length).fill(-1);
  let pdbIdx = 0; let mismatch = false;
  for (let alnIdx = 0; alnIdx < alnSeq.length; alnIdx++) {
    if (alnSeq[alnIdx] !== '-') {
      if (pdbIdx < pdbSeq.length) {
        if (alnSeq[alnIdx] !== pdbSeq[pdbIdx]) mismatch = true;
        map[alnIdx] = pdbIdx; pdbIdx++;
      } else { break; }
    }
  }
  if (pdbIdx !== pdbSeq.length && alnSeq.length > 0) console.warn(`[mapAlignmentToPDB] PDB=${pdbSeq.length} vs aligned non-gaps=${pdbIdx}`);
  if (mismatch) console.warn('[mapAlignmentToPDB] Mismatch between aligned sequence and PDB sequence.');
  return map;
}

// Convert ALIGNMENT POSITION ranges to NGL selection string
function indicesToSelection(compIdx, alnRanges){
  const alnMap = state.alignmentMaps[compIdx];
  const idxMap = state.indexMaps[compIdx];
  const compName = state.files[compIdx]?.name || `Comp ${compIdx}`;

  if(!alnRanges?.length) return '';
  if(!alnMap || !idxMap || !idxMap.length) { console.log(`[indicesToSelection] ${compName}: empty maps.`); return ''; }
  
  const resiSet = new Set();
  for (const r of alnRanges) {
    const a = Math.max(1, r.start), b = Math.min(alnMap.length, r.end);
    for (let p = a; p <= b; p++) {
      const alnPos = p - 1; const pdbTraversalIdx = alnMap[alnPos];
      if (pdbTraversalIdx !== -1) { const entry = idxMap[pdbTraversalIdx]; if (entry) resiSet.add(entry.resi); }
    }
  }
  if(resiSet.size === 0) { console.log(`[indicesToSelection] ${compName}: No matching residues for ${JSON.stringify(alnRanges)}`); return ''; }

  const chainResiMap = new Map();
  for (const entry of idxMap) { if (resiSet.has(entry.resi)) { const chain = entry.chain; if (!chainResiMap.has(chain)) chainResiMap.set(chain, new Set()); chainResiMap.get(chain).add(entry.resi); } }
  if(chainResiMap.size === 0) { console.log(`[indicesToSelection] ${compName}: chainResiMap empty`); return ''; }

  const chainParts = [];
  for (const [chain, resiSetForChain] of chainResiMap.entries()) {
    if (resiSetForChain.size === 0) continue;
    const list = Array.from(resiSetForChain).sort((x,y)=>x-y);
    const resiParts = [];
    let s=list[0], prev=list[0];
    for(let i=1;i<list.length;i++){
      if(list[i] !== prev+1){ resiParts.push(s === prev ? `${s}` : `${s}-${prev}`); s = list[i]; }
      prev = list[i];
    }
    resiParts.push(s === prev ? `${s}` : `${s}-${prev}`);
    const chainSelector = chain === '' ? '' : `:${chain} and `;
    const resiString = resiParts.join(' or ');
    chainParts.push(`(${chainSelector}(${resiString}))`);
  }
  if (chainParts.length === 0) return '';
  const finalSelection = `(polymer and (${chainParts.join(' or ')}))`;
  return finalSelection;
}

function toggleProteinVisibility(displayName) {
  const index = getIndexByNameLoose(displayName);
  if (index === -1) { console.warn(`[ToggleVisibility] Not found: `, displayName); return; }

  const fileData = state.files[index];

  // If turning ON and not loaded yet -> lazy load now
  if (!fileData.active && !fileData.loaded) {
    (async ()=>{
      try {
        let fileObj = fileData.file;
        if (!fileObj && fileData.handle) { fileObj = await getFileFromHandle(fileData.handle); }
        if (!fileObj) { console.warn(`[LazyLoad] No file/handle for ${fileData.name}`); return; }

        console.log(`[LazyLoad] Loading structure for ${fileData.name} ...`);
        const comp = await state.stage.loadFile(fileObj);
        addReps(comp, index);
        state.components[index] = comp;

        // Choose reference if none; otherwise superpose
        if (state.refIndex === null) {
          state.refIndex = index;
        } else {
          try { comp.superpose(state.components[state.refIndex], 'polymer and backbone','polymer and backbone'); }
          catch(e){ console.warn(`[LazyLoad] superpose failed for ${fileData.name}`, e); }
        }

        // Build maps
        const pdbSeq = getSeq(comp);
        const alnSeq = state.sequences[index];
        state.indexMaps[index] = buildIndexMap(comp);
        state.alignmentMaps[index] = mapAlignmentToPDB(pdbSeq, alnSeq);

        fileData.loaded = true;
        fileData.active = true;
        comp.setVisibility(true);
        console.log(`[LazyLoad] Loaded ${fileData.name}. active=true`);

        const seqLabel = document.querySelector(`#align-container .label[title="${CSS.escape(fileData.name)}"]`);
        if (seqLabel) seqLabel.style.color = lastColor(index);
        document.querySelectorAll(`#tree-container [data-name="${CSS.escape(fileData.name)}"]`)
          .forEach(node => node.classList.remove('line-through'));

        applyRangesTo3D();
      } catch (e) {
        console.error(`[LazyLoad] Failed to load ${fileData.name}`, e);
      }
    })();
    return;
  }

  // Already loaded: just toggle visibility
  fileData.active = !fileData.active;
  const isActive = fileData.active;
  console.log(`[ToggleVisibility] ${fileData.name} (index ${index}) active: ${isActive}`);
  state.components[index]?.setVisibility(isActive);
  document.querySelectorAll(`#tree-container [data-name="${CSS.escape(fileData.name)}"]`)
    .forEach(node => { node.classList.toggle('line-through', !isActive); });
  const seqLabel = document.querySelector(`#align-container .label[title="${CSS.escape(fileData.name)}"]`);
  if (seqLabel) seqLabel.style.color = isActive ? lastColor(index) : '#111';
  applyRangesTo3D();
}



// -----------------------------
// Score coloring (smooth) + text contrast
// -----------------------------
function getScoreColor(score) {
  // Accept scores in [-1,1]; map to [0,1]
  const invalid = (score === -1 || score === undefined || score === null || isNaN(score));
  let t = invalid ? 0.5 : (score + 1) / 2;           // center at mid if invalid
  t = Math.max(0, Math.min(1, t));
  // HSV rainbow: blue (240°) -> red (0°)
  const hue = 240 * (1 - t);
  const [r,g,b] = hsvToRgb(hue, 1.0, 1.0);
  return rgbToHex(r,g,b);
}

function hsvToRgb(h, s, v) {
  const c = v * s, hp = (h % 360) / 60, x = c * (1 - Math.abs((hp % 2) - 1));
  let r=0,g=0,b=0;
  if (0<=hp && hp<1){ r=c; g=x; b=0; }
  else if (1<=hp && hp<2){ r=x; g=c; b=0; }
  else if (2<=hp && hp<3){ r=0; g=c; b=x; }
  else if (3<=hp && hp<4){ r=0; g=x; b=c; }
  else if (4<=hp && hp<5){ r=x; g=0; b=c; }
  else if (5<=hp && hp<6){ r=c; g=0; b=x; }
  const m = v - c;
  return [Math.round((r+m)*255), Math.round((g+m)*255), Math.round((b+m)*255)];
}

function rgbToHex(r,g,b){ return '#' + [r,g,b].map(x => x.toString(16).padStart(2,'0')).join(''); }

function pickTextColorOn(bgHex){
  if (!bgHex || bgHex.length!==7) return '#111';
  const r=parseInt(bgHex.slice(1,3),16), g=parseInt(bgHex.slice(3,5),16), b=parseInt(bgHex.slice(5,7),16);
  const yiq=(r*299+g*587+b*114)/1000;
  return yiq>=150?'#111':'#fff';
}

// Google "turbo" colormap approximation -> [r,g,b] in 0..255
function turboRGB(t) {
  const x = Math.min(1, Math.max(0, t));
  const r = 34.61 + x * (1172.33 + x * (-10793.56 + x * (33300.12 + x * (-38394.49 + x * 15327.97))));
  const g = 23.31 + x * (557.33 + x * (1225.33 + x * (-3574.96 + x * (2600.23 + x * -453.24))));
  const b = 27.2  + x * (3211.1 + x * (-15327.97 + x * (27814.0 + x * (-22569.18 + x * 6838.66))));
  return [
    Math.round(Math.min(255, Math.max(0, r))),
    Math.round(Math.min(255, Math.max(0, g))),
    Math.round(Math.min(255, Math.max(0, b)))
  ];
}
function pickTextColorOn(bgHex){ if (!bgHex || bgHex.length!==7) return '#111'; const r=parseInt(bgHex.slice(1,3),16), g=parseInt(bgHex.slice(3,5),16), b=parseInt(bgHex.slice(5,7),16); const yiq=(r*299+g*587+b*114)/1000; return yiq>=150?'#111':'#fff'; }

// -----------------------------
// Tree render (ASCII, clickable, scrollable, no-wrap, toggle-all)
// -----------------------------
function renderTree(treeString) {
  if (!ui.treeContainer) return;
  ui.treeContainer.innerHTML = '';

  // Header + toggle-all
  const header = document.createElement('div');
  header.className = 'flex items-center justify-between mb-2';
  const h = document.createElement('h3');
  h.textContent = 'Phylogenetic Tree';
  h.className = 'font-semibold text-sm';
  const toggleBtn = document.createElement('button');
  toggleBtn.id = 'btn-toggle-all';
  toggleBtn.textContent = 'Show All';
  toggleBtn.className = 'px-2 py-1 text-xs bg-gray-200 rounded';
  header.appendChild(h);
  header.appendChild(toggleBtn);
  ui.treeContainer.appendChild(header);

  // Scrollable container (no wrap; both-axis scroll)
  const wrap = document.createElement('div');
  wrap.className = 'tree-scroll';
  wrap.style.overflow = 'auto';
  wrap.style.whiteSpace = 'nowrap';
  ui.treeContainer.appendChild(wrap);

  // Parse -> build lines
  let tree = null;
  try { tree = parseNewick(treeString || ''); } catch(e) { console.warn('[renderTree] Invalid NEWICK.'); }
  const lines = [];
  if (tree) buildAsciiLines(tree, '', true, lines); else lines.push({prefix:'', name:''});

  // Render
  const pre = document.createElement('pre');
  pre.className = 'font-mono text-xs leading-4';
  pre.style.whiteSpace = 'pre';
  pre.style.overflow = 'auto';
  pre.style.margin = 0;

  const html = lines.map(({prefix, name}) => {
    const safePrefix = escapeHtml(prefix);
    const safeName = escapeHtml(name);
    if (!name) return `${safePrefix}`; // internal group line; no "(group)"
    // Entire name clickable span
    return `${safePrefix}<span class="tree-node" data-name="${safeName}" title="${safeName}" style="white-space:pre; text-decoration-thickness: from-font;">${safeName}</span>`;
  }).join('\n');

  pre.innerHTML = html;
  wrap.appendChild(pre);

  // Click → toggle
  pre.addEventListener('click', (e)=>{
    const t = e.target.closest('.tree-node'); if (!t) return;
    toggleProteinVisibility(t.dataset.name);
  });

  // Toggle-all
  toggleBtn.addEventListener('click', ()=>{
    const anyInactive = state.files.some(f=>!f.active);
    if (anyInactive) {
      state.files.forEach(f=>{ if (!f.active) toggleProteinVisibility(f.name); });
      toggleBtn.textContent = 'Hide All';
    } else {
      state.files.forEach((f, idx)=>{ f.active = false; state.components[idx]?.setVisibility(false); });
      wrap.querySelectorAll('.tree-node').forEach(node => node.classList.add('line-through'));
      document.querySelectorAll('#align-container .label').forEach((el)=> el.style.color = '#111');
      toggleBtn.textContent = 'Show All';
      applyRangesTo3D();
    }
  });
}


// Build structured ASCII lines so we can render the ENTIRE name span
function buildAsciiLines(node, prefix, isLast, out){
  const connector = prefix ? (isLast ? '└─ ' : '├─ ') : '';
  const name = (node.name || '').trim(); // may be empty for internal nodes
  out.push({ prefix: prefix + connector, name }); // name may be '' for groups
  const children = node.children || [];
  const nextPrefix = prefix + (prefix && !isLast ? '│  ' : '   ');
  for (let i = 0; i < children.length; i++) {
    buildAsciiLines(children[i], nextPrefix, i === children.length - 1, out);
  }
}

function escapeHtml(s){
  return String(s).replace(/[&<>"]/g, ch => (
    ch === '&' ? '&amp;' : ch === '<' ? '&lt;' : ch === '>' ? '&gt;' : '&quot;'
  ));
}


// -----------------------------
// Column-wise selection (dblclick->drag->click)
// -----------------------------
function attachColumnSelectionHandlers(){
  const container = ui.alignContainer;
  // clear old listeners to avoid stacking
  container.onmousemove = null;
  container.onclick = null;
  container.ondblclick = null;

  // start selection
  container.ondblclick = (e)=>{
    const cell = e.target.closest('.cell'); if(!cell) return;
    state.selecting.active = true;
    state.selecting.start = Number(cell.dataset.pos);
    state.selecting.end   = state.selecting.start;
    paintDrag();
  };

  // extend selection
  container.onmousemove = (e)=>{
    if(!state.selecting.active) return;
    const cell = e.target.closest('.cell'); if(!cell) return;
    state.selecting.end = Number(cell.dataset.pos);
    paintDrag();
  };

  // commit selection
  container.onclick = ()=>{
    if(!state.selecting.active) return;
    state.selecting.active = false;
    commitDrag();
  };
}

function parseNewick(text) {
  let index = 0; function parse() { if (text[index] === '(') { index++; const node = { children: [] }; while (text[index] !== ')') { node.children.push(parse()); if (text[index] === ',') { index++; } } index++; node.name = readName(); return node; } else { return { name: readName() }; } }
  function readName() { let name = ''; while (text[index] !== ',' && text[index] !== ')' && text[index] !== ';' && index < text.length) { name += text[index]; index++; } if (name.includes(':')) { name = name.substring(0, name.indexOf(':')); } return name.trim(); }
  return parse();
}
function renderTreeNodes(node) {
  if (!node) return null;
  if (node.name && (!node.children || node.children.length === 0)) {
    const li = document.createElement('li'); const span = document.createElement('span');
    span.className = 'tree-node'; span.textContent = node.name; span.dataset.name = node.name;
    const fileData = state.files.find(f => f.name === node.name); if (fileData && !fileData.active) { span.classList.add('line-through'); }
    span.addEventListener('click', () => { toggleProteinVisibility(node.name); });
    li.appendChild(span); return li;
  }
  if (node.children) { const ul = document.createElement('ul'); if (node.name) { const label = document.createElement('li'); label.textContent = node.name; label.style.opacity = '0.5'; ul.appendChild(label); } node.children.forEach(child => { ul.appendChild(renderTreeNodes(child)); }); return ul; }
  return document.createDocumentFragment();
}

// -----------------------------
// Alignment panel with score colors
// -----------------------------
function renderAlignment(){
  console.log('[renderAlignment] Starting render...');
  ui.alignContainer.innerHTML='';
  const table = document.createElement('div'); table.className='space-y-3';
  for(let i=0;i<state.sequences.length;i++){
    const seq = state.sequences[i] || '';
    const row = document.createElement('div'); row.className='row seq flex items-start gap-3';
    const label = document.createElement('div'); label.className='label'; label.title = state.files[i]?.name || `Protein ${i+1}`; label.textContent = (state.files[i]?.name || `Protein ${i+1}`); label.style.color = state.files[i]?.active ? lastColor(i) : '#111'; label.style.cursor = 'pointer'; label.addEventListener('click', ()=>{ toggleProteinVisibility(state.files[i]?.name); }); row.appendChild(label);
    const line = document.createElement('div'); line.className='seq';
    for(let pos=1; pos<=state.maxLen; pos++){
      const span = document.createElement('span'); span.className='cell'; span.dataset.pos=String(pos); span.dataset.protein=String(i); span.textContent = seq[pos-1] || '-'; const score = state.scores[pos-1]; span.style.backgroundColor = getScoreColor(score); span.style.color = pickTextColorOn(span.style.backgroundColor); line.appendChild(span);
    }
    row.appendChild(line);
    const idxR = document.createElement('div'); idxR.className='index'; const ungappedLen = state.indexMaps[i]?.length || 0; idxR.textContent = String(ungappedLen); row.appendChild(idxR);
    table.appendChild(row);
  }
  const sep = document.createElement('div'); sep.className='gridline'; table.appendChild(sep);
  const scoreRow = document.createElement('div'); scoreRow.className='row seq flex items-start gap-3';
  const scoreLabel = document.createElement('div'); scoreLabel.className='label'; scoreLabel.textContent = "Score"; scoreRow.appendChild(scoreLabel);
  const scoreLine = document.createElement('div'); scoreLine.className='seq';
  for(let pos=1; pos<=state.maxLen; pos++){
    const scoreVal = state.scores[pos-1]; const span = document.createElement('span'); span.className='cell score-cell'; span.dataset.pos=String(pos);
    let scoreText = '-'; if (scoreVal !== -1 && scoreVal !== undefined && scoreVal !== null) { scoreText = String(Math.round(scoreVal * 100)); }
    span.textContent = scoreText; span.style.backgroundColor = getScoreColor(scoreVal); span.style.color = pickTextColorOn(span.style.backgroundColor); scoreLine.appendChild(span);
  }
  scoreRow.appendChild(scoreLine); table.appendChild(scoreRow);
  ui.alignContainer.appendChild(table);
  attachColumnSelectionHandlers(); repaintRanges();
  console.log('[renderAlignment] Render complete.');
}

function lastColor(idx){ const scale = state.colorScales[idx % state.colorScales.length]; return scale[scale.length-1]; }

// -----------------------------
// Column-wise selection (dblclick->drag->click)
// -----------------------------
function attachColumnSelectionHandlers(){
  const container = ui.alignContainer; container.onmousemove = null; container.onclick = null; container.ondblclick=null;
  container.ondblclick = (e)=>{ const cell = e.target.closest('.cell'); if(!cell) return; state.selecting.active = true; state.selecting.start = Number(cell.dataset.pos); state.selecting.end = state.selecting.start; paintDrag(); };
  container.onmousemove = (e)=>{ if(!state.selecting.active) return; const cell = e.target.closest('.cell'); if(!cell) return; state.selecting.end = Number(cell.dataset.pos); paintDrag(); };
  container.onclick = ()=>{ if(!state.selecting.active) return; state.selecting.active = false; commitDrag(); };
}

function paintDrag(){ const {start,end} = state.selecting; const a = Math.min(start,end), b = Math.max(start,end); document.querySelectorAll('.cell').forEach(el=>{ const pos = Number(el.dataset.pos); el.classList.toggle('sel', pos>=a && pos<=b); }); }

function commitDrag(){
  const {start,end} = state.selecting; const a = Math.min(start,end), b = Math.max(start,end);
  const newRange = {start: a, end: b}; console.log(`[commitDrag] User dragged alignment positions ${a}-${b}`);
  state.ranges = mergeRanges([...state.ranges, newRange]); ui.rangesInput.value = rangesToText(state.ranges); applyRangesTo3D(); state.selecting = { active:false, start:-1, end:-1 }; repaintRanges();
}

// -----------------------------
// Range helpers
// -----------------------------
function listToRanges(list) { if (!list.length) return []; const sorted = [...new Set(list)].sort((a, b) => a - b); const ranges = []; let start = sorted[0], end = sorted[0]; for (let i = 1; i < sorted.length; i++) { if (sorted[i] === end + 1) { end = sorted[i]; } else { ranges.push({ start, end }); start = sorted[i]; end = sorted[i]; } } ranges.push({ start, end }); return ranges; }
function mergeRanges(arr){ const a = arr.map(x=>({start:x.start, end:x.end})).sort((x,y)=>x.start-y.start); const out=[]; for(const r of a){ if(!out.length || r.start>out[out.length-1].end+1){ out.push({start:r.start,end:r.end}); } else { out[out.length-1].end = Math.max(out[out.length-1].end, r.end); } } return out; }
// Canonicalize ranges back to text
function rangesToText(arr){ return arr.map(r=> r.start===r.end? `${r.start}` : `${r.start}-${r.end}`).join(', '); }

// Parse messy user text and auto-fix -> canonical ranges
function parseAndFixRanges(text, maxLen){
  // keep groups made of digits and hyphens; split by anything else
  const tokens = (text || '').split(/[^0-9\\-]+/).filter(Boolean);
  const pairs = [];
  for (const tok of tokens){
    const nums = tok.split('-').filter(Boolean).map(n=>parseInt(n,10)).filter(n=>Number.isFinite(n));
    if (nums.length === 1){ pairs.push({start:nums[0], end:nums[0]}); }
    else if (nums.length >= 2){ const a=Math.min(nums[0],nums[1]), b=Math.max(nums[0],nums[1]); pairs.push({start:a,end:b}); }
  }
  // Clamp to [1,maxLen], drop invalid, merge
  const clamped = pairs.map(r=>({start:Math.max(1, Math.min(maxLen||Infinity, r.start)),
                                  end:Math.max(1, Math.min(maxLen||Infinity, r.end))}))
                       .filter(r=>r.start<=r.end);
  const merged = mergeRanges(clamped);
  return { cleaned: rangesToText(merged), ranges: merged };
}
function textToRanges(txt){ const out=[]; const s=(txt||'').split(','); for(const tok of s){ const t = tok.trim(); if(!t) continue; const m = t.match(/^(\d+)(?:-(\d+))?$/); if(!m) continue; const a = parseInt(m[1],10); const b = m[2]? parseInt(m[2],10): a; if(Number.isFinite(a) && Number.isFinite(b)) out.push({start:Math.min(a,b), end:Math.max(a,b)}); } return mergeRanges(out); }

// NEW: Dilate/pad ranges to avoid NGL short-segment rendering issues
/**
 * Expand each alignment range by `pad` on both sides and ensure minimum span `minLen`.
 * This helps NGL reliably render selections with length < 3.
 */
function dilateAlignmentRanges(ranges, pad=1, minLen=3, maxLen=state.maxLen) {
  if (!ranges || ranges.length === 0) return [];
  const expanded = [];
  for (const r of ranges) {
    let a = Math.max(1, r.start - pad);
    let b = Math.min(maxLen, r.end + pad);
    const need = Math.max(0, minLen - (b - a + 1));
    if (need > 0) {
      const leftAdd = Math.min(Math.floor((need+1)/2), a-1);
      a -= leftAdd;
      const rightAdd = need - leftAdd;
      b = Math.min(maxLen, b + rightAdd);
    }
    expanded.push({ start: a, end: b });
  }
  return mergeRanges(expanded);
}

function repaintRanges(){ document.querySelectorAll('.cell.sel').forEach(el=> el.classList.remove('sel')); if(state.ranges.length===0) return; for(const r of state.ranges){ const a=r.start, b=r.end; document.querySelectorAll('.cell').forEach(el=>{ const p=Number(el.dataset.pos); if(p>=a && p<=b) el.classList.add('sel'); }); } }

function applyRangesTo3D(){
  console.log('[APPLY 3D] Applying ranges:', JSON.stringify(state.ranges));
  const hasSel = state.ranges.length>0;

  for (let i=0; i<state.components.length; i++){
    const comp = state.components[i]; if(!comp) continue;
    const isActive = state.files[i]?.active !== false;

    if (!isActive) {
      setRepVisibility(comp, { full:false, sel:false, dim:false });
      continue;
    }

    if (hasSel) {
      // Per-protein, gap-aware padding to ensure >=3 consecutive non-gap residues
      const perProtRanges = padRangesPerProtein(i, state.ranges, /*targetRun*/3);
      console.log(`[APPLY 3D] ${state.files[i]?.name}: padded ranges ->`, JSON.stringify(perProtRanges));

      const sel = indicesToSelection(i, perProtRanges);
      setRepVisibility(comp, { full:false, sel:true, dim:true });
      if (sel && sel.trim()) {
        comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection(sel);
        comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('polymer');
      } else {
        // fall back to dim whole polymer (rare if mapping empty)
        comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection('none');
        comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('polymer');
      }
    } else {
      setRepVisibility(comp, { full:true, sel:false, dim:false });
      comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection('');
      comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('');
    }
  }
}


function canonicalName(s){
  return String(s || '')
    .trim()
    .replace(/\u00A0/g,' ')        // non-breaking spaces -> spaces
    .replace(/\s+/g,' ')           // collapse internal whitespace
    .replace(/[\r\n\t]/g,'')       // strip control whitespace
    .replace(/\s/g,'_')            // tree may use spaces; JSON often uses underscores
    .toLowerCase();
}

function getIndexByNameLoose(displayName){
  const cand = canonicalName(displayName);

  // Exact via map
  if (state.nameToIndex.has(cand)) return state.nameToIndex.get(cand);

  // Fallbacks: try exact string (case-insensitive), startsWith/endsWith
  let idx = state.files.findIndex(f => canonicalName(f?.name) === cand);
  if (idx !== -1) return idx;

  idx = state.files.findIndex(f => canonicalName(f?.name).startsWith(cand) || cand.startsWith(canonicalName(f?.name)));
  if (idx !== -1) return idx;

  idx = state.files.findIndex(f => canonicalName(f?.name).endsWith(cand) || cand.endsWith(canonicalName(f?.name)));
  if (idx !== -1) return idx;

  console.warn(`[Lookup] Could not resolve '${displayName}' (canon='${cand}'). Known examples:`,
    state.files.slice(0,5).map(f=>f?.name));
  return -1;
}

// longest run of consecutive, non-gap, mapped residues within [a,b] (1-based aln positions)
function longestNonGapRunForProtein(compIdx, a, b){
  const seq = state.sequences[compIdx] || '';
  const alnMap = state.alignmentMaps[compIdx];
  if (!alnMap || !alnMap.length) return 0;
  let best = 0, cur = 0;
  const A = Math.max(1, a), B = Math.min(b, alnMap.length);
  for (let pos = A; pos <= B; pos++){
    const c = seq[pos-1];
    const mapped = alnMap[pos-1] !== -1;
    if (c && c !== '-' && mapped) { cur++; best = Math.max(best, cur); }
    else { cur = 0; }
  }
  return best;
}

// Expand [start,end] until we reach a run of >= targetRun non-gap residues for this protein
function expandRangeToRun(compIdx, start, end, targetRun=3){
  const maxLen = state.maxLen || 0;
  let a = Math.max(1, start), b = Math.min(maxLen, end);
  let guard = maxLen + 10;  // safety against infinite loops
  while (longestNonGapRunForProtein(compIdx, a, b) < targetRun && guard-- > 0){
    // Expand symmetrically if possible; otherwise push the side with room
    const canL = a > 1, canR = b < maxLen;
    if (canL && canR) { a--; b++; }
    else if (canL) { a--; }
    else if (canR) { b++; }
    else { break; } // no room left
  }
  return { start:a, end:b };
}



// Return contiguous runs of true values in mask as alignment ranges [{start,end}] (1-based).
function maskToRuns(mask){
  const runs = [];
  let i = 0, n = mask.length;
  while (i < n){
    while (i < n && !mask[i]) i++;
    if (i >= n) break;
    let j = i;
    while (j < n && mask[j]) j++;
    runs.push({ start: i+1, end: j }); // j is 0-based exclusive, so end = j
    i = j;
  }
  return runs;
}

// Compute distance from an alignment interval to a run (0 if they overlap)
function intervalDistance(aStart, aEnd, r){
  if (aEnd < r.start) return r.start - aEnd;
  if (r.end < aStart) return aStart - r.end;
  return 0;
}

// Choose a window [wStart, wEnd] of size windowSize (<= run length) inside `run`,
// centered as close as possible to `center` (alignment position).
function windowInsideRun(run, windowSize, center){
  const runLen = run.end - run.start + 1;
  const size = Math.min(windowSize, runLen);
  // Ideal start to center the window on `center`
  let idealStart = Math.floor(center - Math.floor(size/2));
  // Clamp to run bounds
  idealStart = Math.max(run.start, Math.min(idealStart, run.end - size + 1));
  return { start: idealStart, end: idealStart + size - 1 };
}

// Given an original selection [start,end] in alignment positions, find a contiguous
// window of at most 3 valid residues for this protein.
// Preference order:
// 1) A run overlapping the original selection: take up to 3 around the overlap center.
// 2) Otherwise, the nearest run to the selection midpoint: take up to 3 near it.
// If no runs at all -> return null (means "select nothing" for this protein).
function selectUpTo3ValidForProtein(compIdx, start, end){
  const mask = buildValidMask(compIdx);
  const runs = maskToRuns(mask);
  if (runs.length === 0) return null; // no real residues at all

  const A = Math.max(1, start), B = Math.min(end, mask.length);
  const selMid = Math.floor((A + B) / 2);

  // First, find overlapping runs
  const overlapping = runs.filter(r => !(r.end < A || r.start > B));
  if (overlapping.length > 0){
    // Use the overlapping run whose overlap center is closest to selMid
    let best = null, bestDist = Infinity;
    for (const r of overlapping){
      const oStart = Math.max(r.start, A);
      const oEnd   = Math.min(r.end, B);
      const oMid   = Math.floor((oStart + oEnd)/2);
      const d      = Math.abs(oMid - selMid);
      if (d < bestDist){ best = r; bestDist = d; }
    }
    // Window up to 3 inside that run centered on selMid (or overlap mid, similar outcome)
    const win = windowInsideRun(best, /*windowSize*/3, selMid);
    return win;
  }

  // Otherwise, pick the nearest run (min distance to [A,B])
  let nearest = null, nd = Infinity;
  for (const r of runs){
    const d = intervalDistance(A, B, r);
    if (d < nd){ nearest = r; nd = d; }
  }
  if (!nearest) return null;

  const win = windowInsideRun(nearest, /*windowSize*/3, selMid);
  return win;
}

// Map a list of user ranges to per-protein capped windows (<=3 valid AAs), merging windows
// that may become adjacent as a result.
function capRangesPerProteinToMax3(compIdx, ranges){
  if (!ranges?.length) return [];
  const out = [];
  for (const r of ranges){
    const w = selectUpTo3ValidForProtein(compIdx, r.start, r.end);
    if (w) out.push(w); // only keep if we actually found real residues
  }
  return mergeRanges(out);
}

// Build mask: true if aligned position is a real residue and maps to 3D
function buildValidMask(compIdx){
  const seq = state.sequences[compIdx] || '';
  const alnMap = state.alignmentMaps[compIdx];
  const n = (alnMap && alnMap.length) ? alnMap.length : 0;
  const mask = new Array(n);
  for (let i=0; i<n; i++){
    const c = seq[i];
    mask[i] = (c && c !== '-' && alnMap[i] !== -1);
  }
  return mask;
}

function countValidIn(mask, L, R){
  let cnt = 0; const n = mask.length;
  L = Math.max(1, L); R = Math.min(R, n);
  for (let i=L-1; i<=(R-1); i++) if (mask[i]) cnt++;
  return cnt;
}

/**
 * Expand [A,B] (alignment positions, 1-based) until there are at least K valid residues
 * for this protein, using minimal symmetric expansion through gaps.
 * Rules:
 *  - If initial valid count == 0 => return null  (select nothing)
 *  - If initial valid count >= K => return {start:A, end:B} (use as-is)
 *  - Else expand outward: [A-d, B+d], d = 1,2,... until count >= K or bounds reached
 */
function expandWindowToAtLeastKValid(compIdx, A, B, K=3){
  const mask = buildValidMask(compIdx);
  const n = mask.length;
  if (n === 0) return null;

  let L = Math.max(1, A), R = Math.min(B, n);
  let count = countValidIn(mask, L, R);
  if (count === 0) return null;         // (a) no real residues -> select nothing
  if (count >= K) return { start: A, end: B }; // (c) already ≥K -> as-is

  // (b) expand minimally until ≥K
  const maxD = Math.max(L-1, n-R);
  for (let d=1; d<=maxD; d++){
    const newL = Math.max(1, A - d);
    const newR = Math.min(n, B + d);
    if (newL === L && newR === R) continue;
    L = newL; R = newR;
    count = countValidIn(mask, L, R);
    if (count >= K) return { start: L, end: R };
  }
  // Could not reach K (very gappy); return the widest we got if it had >0 valid (it does)
  return { start: L, end: R };
}

/**
 * For a list of user ranges, apply the above rule per protein:
 * - each range independently expands to include ≥3 real residues (if possible),
 * - ranges with 0 real residues for that protein are dropped,
 * - result is merged to keep it tidy.
 */
function padRangesPerProteinToAtLeastK(compIdx, ranges, K=3){
  if (!ranges?.length) return [];
  const out = [];
  for (const r of ranges){
    const w = expandWindowToAtLeastKValid(compIdx, r.start, r.end, K);
    if (w) out.push(w);
  }
  return mergeRanges(out);
}

// Return contiguous runs of true values in mask as alignment ranges [{start,end}] (1-based).
function maskToRuns(mask){
  const runs = [];
  let i = 0, n = mask.length;
  while (i < n){
    while (i < n && !mask[i]) i++;
    if (i >= n) break;
    let j = i;
    while (j < n && mask[j]) j++;
    runs.push({ start: i+1, end: j }); // j is 0-based exclusive, so end = j
    i = j;
  }
  return runs;
}

// Compute distance from an alignment interval to a run (0 if they overlap)
function intervalDistance(aStart, aEnd, r){
  if (aEnd < r.start) return r.start - aEnd;
  if (r.end < aStart) return aStart - r.end;
  return 0;
}

// Choose a window [wStart, wEnd] of size windowSize (<= run length) inside `run`,
// centered as close as possible to `center` (alignment position).
function windowInsideRun(run, windowSize, center){
  const runLen = run.end - run.start + 1;
  const size = Math.min(windowSize, runLen);
  // Ideal start to center the window on `center`
  let idealStart = Math.floor(center - Math.floor(size/2));
  // Clamp to run bounds
  idealStart = Math.max(run.start, Math.min(idealStart, run.end - size + 1));
  return { start: idealStart, end: idealStart + size - 1 };
}

// Given an original selection [start,end] in alignment positions, find a contiguous
// window of at most 3 valid residues for this protein.
// Preference order:
// 1) A run overlapping the original selection: take up to 3 around the overlap center.
// 2) Otherwise, the nearest run to the selection midpoint: take up to 3 near it.
// If no runs at all -> return null (means "select nothing" for this protein).
function selectUpTo3ValidForProtein(compIdx, start, end){
  const mask = buildValidMask(compIdx);
  const runs = maskToRuns(mask);
  if (runs.length === 0) return null; // no real residues at all

  const A = Math.max(1, start), B = Math.min(end, mask.length);
  const selMid = Math.floor((A + B) / 2);

  // First, find overlapping runs
  const overlapping = runs.filter(r => !(r.end < A || r.start > B));
  if (overlapping.length > 0){
    // Use the overlapping run whose overlap center is closest to selMid
    let best = null, bestDist = Infinity;
    for (const r of overlapping){
      const oStart = Math.max(r.start, A);
      const oEnd   = Math.min(r.end, B);
      const oMid   = Math.floor((oStart + oEnd)/2);
      const d      = Math.abs(oMid - selMid);
      if (d < bestDist){ best = r; bestDist = d; }
    }
    // Window up to 3 inside that run centered on selMid (or overlap mid, similar outcome)
    const win = windowInsideRun(best, /*windowSize*/3, selMid);
    return win;
  }

  // Otherwise, pick the nearest run (min distance to [A,B])
  let nearest = null, nd = Infinity;
  for (const r of runs){
    const d = intervalDistance(A, B, r);
    if (d < nd){ nearest = r; nd = d; }
  }
  if (!nearest) return null;

  const win = windowInsideRun(nearest, /*windowSize*/3, selMid);
  return win;
}

// Map a list of user ranges to per-protein capped windows (<=3 valid AAs), merging windows
// that may become adjacent as a result.
function capRangesPerProteinToMax3(compIdx, ranges){
  if (!ranges?.length) return [];
  const out = [];
  for (const r of ranges){
    const w = selectUpTo3ValidForProtein(compIdx, r.start, r.end);
    if (w) out.push(w); // only keep if we actually found real residues
  }
  return mergeRanges(out);
}

function applyRangesTo3D(){
  console.log('[APPLY 3D] Applying ranges:', JSON.stringify(state.ranges));
  const hasSel = state.ranges.length > 0;

  for (let i = 0; i < state.components.length; i++){
    const comp = state.components[i]; if (!comp) continue;
    const isActive = state.files[i]?.active !== false;

    if (!isActive) {
      setRepVisibility(comp, { full:false, sel:false, dim:false });
      continue;
    }

    if (hasSel) {
      // Per protein: expand to reach ≥3 real residues; drop if none
      const perProtRanges = padRangesPerProteinToAtLeastK(i, state.ranges, /*K*/3);
      console.log(`[APPLY 3D] ${state.files[i]?.name}: ranges→`, JSON.stringify(perProtRanges));

      const sel = (perProtRanges.length > 0) ? indicesToSelection(i, perProtRanges) : '';
      setRepVisibility(comp, { full:false, sel:true, dim:true });
      if (sel && sel.trim()) {
        comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection(sel);
        comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('polymer');
      } else {
        // No real residues for this protein in/near the selection → just dim as context
        comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection('none');
        comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('polymer');
      }
    } else {
      setRepVisibility(comp, { full:true, sel:false, dim:false });
      comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection('');
      comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('');
    }
  }
}


// For a list of ranges, expand each for this protein, then merge
function padRangesPerProtein(compIdx, ranges, targetRun=3){
  if (!ranges?.length) return [];
  const expanded = ranges.map(r => expandRangeToRun(compIdx, r.start, r.end, targetRun));
  // merge after per-protein expansion
  return mergeRanges(expanded);
}

// ----- File System Access API helpers -----
async function pickLocalPDBDirectory() {
  if (!('showDirectoryPicker' in window)) {
    throw new Error('File System Access API not supported in this browser.');
  }
  const dirHandle = await window.showDirectoryPicker();
  return dirHandle;
}

async function indexPDBHandlesByName(dirHandle) {
  const map = new Map(); // name (no ext) -> FileSystemFileHandle
  for await (const [name, handle] of dirHandle.entries()) {
    if (handle.kind !== 'file') continue;
    if (!/\\.(pdb|cif)$/i.test(name)) continue;
    const key = name.replace(/\\.(pdb|cif)$/i, '');
    map.set(key, handle);
  }
  return map;
}

async function getFileFromHandle(handle) {
  // convert handle to File when needed
  return await handle.getFile();
}

// -----------------------------
// Self-tests
// -----------------------------
(function selfTests(){
  console.log('[TEST] Running smoke tests…');
  console.assert(typeof NGL !== 'undefined', 'NGL available');
  console.assert(document.getElementById('viewport'), '#viewport exists');
  console.assert(typeof indicesToSelection === 'function', 'indicesToSelection exists');
  const t1 = textToRanges('1-5, 7, 6-10, 12-12'); console.assert(rangesToText(t1) === '1-10, 12', 'merge/print ranges');
  const pdbSeq = "VFPGA"; const alnSeq = "--V-FP-G--A"; const alnMap = mapAlignmentToPDB(pdbSeq, alnSeq);
  console.assert(alnMap.length === 11, 'map length test');
  console.assert(alnMap[2] === 0, 'map V test'); console.assert(alnMap[4] === 1, 'map F test'); console.assert(alnMap[5] === 2, 'map P test'); console.assert(alnMap[7] === 3, 'map G test'); console.assert(alnMap[10] === 4, 'map A test'); console.assert(alnMap[0] === -1, 'map gap test');
  state.indexMaps = [ Array.from({length:5}, (_,k)=>({chain:'A', resi:k+101})) ]; state.alignmentMaps = [ alnMap ]; const selStr = indicesToSelection(0, [{start:4, end:8}]); console.assert(selStr === '(polymer and (:A and (102-104)))', 'indicesToSelection test');
  state.indexMaps = []; state.alignmentMaps = []; console.log('[TEST] OK');
})();

// -----------------------------
// Init
// -----------------------------
(function init(){
  ui.btnClearSelection?.addEventListener('click', ()=>{ state.ranges=[]; ui.rangesInput.value=''; repaintRanges(); applyRangesTo3D(); });
  ui.btnSelectByScore?.addEventListener('click', () => {
    const cutoffVal = parseFloat(ui.scoreCutoffInput.value);
    if (isNaN(cutoffVal)) { alert("Please enter a valid score cutoff (e.g., 90)."); return; }
    const scoreThreshold = cutoffVal / 100.0;
    const positions = []; for(let i = 0; i < state.scores.length; i++) { const score = state.scores[i]; if (score !== null && score !== undefined && score !== -1 && score >= scoreThreshold) { positions.push(i + 1); } }
    if (positions.length === 0) { alert(`No positions found with score >= ${cutoffVal}`); state.ranges = []; }
    else { console.log(`[SelectByScore] Found ${positions.length} positions. First: ${positions[0]}`); state.ranges = listToRanges(positions); }
    ui.rangesInput.value = rangesToText(state.ranges); repaintRanges(); applyRangesTo3D();
  });
  ui.rangesInput?.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') {
      e.preventDefault();
      const { cleaned, ranges } = parseAndFixRanges(ui.rangesInput.value, state.maxLen);
      ui.rangesInput.value = cleaned;
      state.ranges = ranges;
      repaintRanges();
      applyRangesTo3D();
    }
  });
  console.log('[READY] App initialized');
})();
