
    console.log('[INIT] JSON Alignment build loading');

    // -----------------------------
    // State
    // -----------------------------
    const state = {
      stage: null,
      files: [],              // [{file, name, active}] - now built from JSON
      components: [],         // NGL Components
      sequences: [],          // strings (from JSON 'aa')
      scores: [],             // numbers (from JSON 'scores')
      indexMaps: [],          // per component: PDB traversal index -> {chain,resi}
      alignmentMaps: [],      // per component: alignment pos -> PDB traversal index
      maxLen: 0,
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

    const ui = {
      jsonFileInput: document.getElementById('json-file-input'),
      pdbFileInput: document.getElementById('pdb-file-input'),
      btnLoadAlign: document.getElementById('btn-load-align'),
      btnRecenter: document.getElementById('btn-recenter'),
      btnClearAll: document.getElementById('btn-clear-all'),
      alignContainer: document.getElementById('align-container'),
      rangesInput: document.getElementById('ranges-input'),
      btnClearSelection: document.getElementById('btn-clear-selection'),
      treeContainer: document.getElementById('tree-container'), // NEW
      scoreCutoffInput: document.getElementById('score-cutoff-input'), // NEW
      btnSelectByScore: document.getElementById('btn-select-by-score'), // NEW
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
    // Load & align (NEW LOGIC)
    // -----------------------------
    ui.btnLoadAlign?.addEventListener('click', async ()=>{
      console.log('[LoadAlign] Button clicked.');
      const jsonFile = ui.jsonFileInput.files?.[0];
      const pdbFiles = ui.pdbFileInput.files;

      if(!jsonFile) { alert('Please select a JSON alignment file.'); return; }
      if(!pdbFiles || pdbFiles.length === 0) { alert('Please select the PDB files (or folder).'); return; }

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
      
      // Create a map of the PDB files for fast lookup
      const pdbFileMap = new Map();
      for (const f of pdbFiles) {
        // Normalize the key by removing .pdb or .cif extensions
        const key = f.name.replace(/\.(pdb|cif)$/i, '');
        pdbFileMap.set(key, f);
      }
      console.log(`[LoadAlign] Created map from ${pdbFileMap.size} PDB files. First key: '${pdbFileMap.keys().next().value}'`); // DEBUG

      ensureStage();
      state.stage.removeAllComponents();
      // Reset all state
      state.files = []; state.components = []; state.sequences = []; state.indexMaps = []; 
      state.alignmentMaps = []; state.ranges = []; state.maxLen = 0;
      state.scores = jsonData.scores || [];
      console.log('[LoadAlign] State reset.');

      // --- 1. Populate state.files and state.sequences from JSON ---
      console.log('[LoadAlign] Matching JSON entries to PDB files...');
      for (const entry of jsonData.entries) {
        // The entry.name is assumed to be the normalized key
        const pdbFile = pdbFileMap.get(entry.name); // This lookup should now work
        if (pdbFile) {
          console.log(`[LoadAlign] Matched entry '${entry.name}' to file '${pdbFile.name}'`); // DEBUG
          state.files.push({ file: pdbFile, name: entry.name, active: true });
          state.sequences.push(entry.aa);
        } else {
          console.warn(`[LoadAlign] PDB file not found for entry: ${entry.name}`); // This will still fire for non-matches
          state.files.push({ file: null, name: entry.name, active: false });
          state.sequences.push(entry.aa); 
        }
      }

      if (state.files.length === 0 || state.files.every(f => !f.file)) {
        alert('No matching PDB files were found for the entries in the JSON. Check filenames.');
        console.error('[LoadAlign] No matching PDB files found. Aborting.');
        return;
      }
      
      state.maxLen = Math.max(...state.sequences.map(s=>s.length),0);
      console.log(`[LoadAlign] Alignment length (maxLen): ${state.maxLen}`);

      // --- 2. Load reference structure (first valid file) ---
      let refComp = null;
      let refIdx = -1;
      console.log('[LoadAlign] Loading reference structure...');
      for (let i = 0; i < state.files.length; i++) {
        const refData = state.files[i];
        if (!refData.file) {
          console.log(`[LoadAlign] Skipping index ${i} (no file)`);
          state.components.push(null);
          state.indexMaps.push([]);
          state.alignmentMaps.push(new Int32Array(state.maxLen).fill(-1));
          continue;
        }

        console.log(`[LoadAlign] Loading reference: ${refData.name}`);
        try {
          refComp = await state.stage.loadFile(refData.file);
          console.log(`[LoadAlign] NGL loaded file: ${refData.name}`);
          refIdx = i;
          
          addReps(refComp, i); refComp.setVisibility(refData.active);
          state.components.push(refComp);
          
          const pdbSeq = getSeq(refComp);
          const alnSeq = state.sequences[i];
          const idxMap = buildIndexMap(refComp);
          const alnMap = mapAlignmentToPDB(pdbSeq, alnSeq);
          
          state.indexMaps.push(idxMap);
          state.alignmentMaps.push(alnMap);

          console.log(`[LoadAlign] ${refData.name}: PDB Seq ${pdbSeq.length}, Aln Seq ${alnSeq.length}, IdxMap ${idxMap.length}, AlnMap ${alnMap.length}`);
          break; // Found our reference
        } catch (e) {
          console.error(`[LoadAlign] FAILED to load or process reference file ${refData.name}`, e);
          alert(`Error loading reference file ${refData.name}: ${e.message}`);
          // Add placeholders so array indices don't break
          state.components.push(null);
          state.indexMaps.push([]);
          state.alignmentMaps.push(new Int32Array(state.maxLen).fill(-1));
          // Don't break, keep looking for a valid reference
          refComp = null; 
        }
      }

      if (!refComp) {
        alert("Could not load any valid PDB file to use as a reference.");
        console.error('[LoadAlign] No valid reference component loaded. Aborting.');
        return;
      }
      console.log(`[LoadAlign] Reference loaded: ${state.files[refIdx].name}`);

      // --- 3. Load and align all other structures ---
      console.log('[LoadAlign] Loading and aligning mobile structures...');
      for(let i = refIdx + 1; i < state.files.length; i++){
        const fileData = state.files[i];
        if (!fileData.file) {
          console.log(`[LoadAlign] Skipping index ${i} (no file)`);
          state.components.push(null);
          state.indexMaps.push([]);
          state.alignmentMaps.push(new Int32Array(state.maxLen).fill(-1));
          continue;
        }

        console.log(`[LoadAlign] Loading mobile: ${fileData.name}`);
        try {
          const c = await state.stage.loadFile(fileData.file);
          console.log(`[LoadAlign] NGL loaded file: ${fileData.name}`);
          
          try{ c.superpose(refComp,'polymer and backbone','polymer and backbone'); }catch(e){ console.warn(`Failed to superpose ${fileData.name}`, e) }
          addReps(c, i); c.setVisibility(fileData.active);
          state.components.push(c);
          
          const pdbSeq = getSeq(c);
          const alnSeq = state.sequences[i];
          const idxMap = buildIndexMap(c);
          const alnMap = mapAlignmentToPDB(pdbSeq, alnSeq);

          state.indexMaps.push(idxMap);
          state.alignmentMaps.push(alnMap);
          console.log(`[LoadAlign] ${fileData.name}: PDB Seq ${pdbSeq.length}, Aln Seq ${alnSeq.length}, IdxMap ${idxMap.length}, AlnMap ${alnMap.length}`);
        } catch (e) {
           console.error(`[LoadAlign] FAILED to load or process mobile file ${fileData.name}`, e);
           // Add placeholders
           state.components.push(null);
           state.indexMaps.push([]);
           state.alignmentMaps.push(new Int32Array(state.maxLen).fill(-1));
        }
      }

      console.log(`[LoadAlign] All files processed. Rendering...`);
      state.stage.autoView();
      renderTree(jsonData.tree || ''); // NEW: Render the tree
      renderAlignment();
    });

    ui.btnClearAll?.addEventListener('click', ()=>{
      console.log('[ClearAll] Clearing stage and state.');
      state.stage?.removeAllComponents();
      state.files = []; state.components=[]; state.sequences=[]; state.indexMaps=[]; state.alignmentMaps=[]; state.ranges=[]; state.maxLen=0; state.scores=[];
      ui.alignContainer.innerHTML='';
      ui.treeContainer.innerHTML = ''; // NEW: Clear tree
    });

    ui.btnRecenter?.addEventListener('click', ()=> {
      console.log('[Recenter] Auto-viewing stage.');
      state.stage?.autoView();
    });

    function getSeq(comp){ try{ return comp.structure.getSequence().join(''); }catch(_){ return ''; } }

    // Build a position→(chain,resi) map by traversing polymer residues in order
    // This map's index is the "PDB traversal index" (0 to N-1 for N residues)
    function buildIndexMap(comp){
      const map = [];
      const compName = comp.name || 'component'; // Get a name for logging
      try{
        const s = comp.structure;
        if (!s) {
          console.warn(`[INDEXMAP] ${compName}: comp.structure is null or undefined.`);
          return [];
        }
        s.eachPolymer(polymer => {
          polymer.eachResidue(rp => {
            map.push({ chain: rp.chainname || '', resi: rp.resno });
          });
        });
        if (map.length === 0) {
            console.warn(`[INDEXMAP] ${compName}: buildIndexMap found 0 residues.`);
        } else {
            console.log(`[INDEXMAP] ${compName}: Successfully built map with ${map.length} residues. First: ${map[0].chain}${map[0].resi}`);
        }
      }catch(e){ 
        console.error(`[INDEXMAP] ${compName}: buildIndexMap FAILED with error:`, e); 
      }
      return map;
    }
    
    /**
     * Creates a map from alignment position (gapped) to PDB traversal index (ungapped).
     * @param {string} pdbSeq - The ungapped sequence from getSeq(comp).
     * @param {string} alnSeq - The gapped sequence from JSON ('aa').
     * @returns {Int32Array} - A map where map[alnPos] = pdbTraversalIdx, or -1 for gaps.
     */
    function mapAlignmentToPDB(pdbSeq, alnSeq) {
      const map = new Int32Array(alnSeq.length).fill(-1);
      let pdbIdx = 0; // Pointer for the ungapped PDB sequence
      let mismatch = false;
      for (let alnIdx = 0; alnIdx < alnSeq.length; alnIdx++) {
        if (alnSeq[alnIdx] !== '-') {
          if (pdbIdx < pdbSeq.length) {
            // Sanity check
            if (alnSeq[alnIdx] !== pdbSeq[pdbIdx]) mismatch = true;
            map[alnIdx] = pdbIdx;
            pdbIdx++;
          } else {
            // This is ok, PDB might be shorter than alignment
            // console.warn("[mapAlignmentToPDB] PDB sequence is shorter than aligned sequence expects.");
            break; 
          }
        }
      }
      if (pdbIdx !== pdbSeq.length && alnSeq.length > 0) {
        console.warn(`[mapAlignmentToPDB] PDB seq length (${pdbSeq.length}) and aligned non-gap count (${pdbIdx}) do not match.`);
      }
      if (mismatch) {
        console.warn("[mapAlignmentToPDB] Mismatch found between aligned sequence and PDB sequence. Mapping may be incorrect.");
      }
      return map;
    }


    /**
     * NEW: Converts ALIGNMENT POSITION ranges to an NGL selection string.
     * @param {number} compIdx - The component index.
     * @param {Array} alnRanges - Array of {start, end} alignment position ranges (1-based).
     * @returns {string} - An NGL selection string.
     */
    function indicesToSelection(compIdx, alnRanges){
      const alnMap = state.alignmentMaps[compIdx]; // alnPos -> pdbTraversalIdx
      const idxMap = state.indexMaps[compIdx];     // pdbTraversalIdx -> {chain, resi}
      const compName = state.files[compIdx]?.name || `Comp ${compIdx}`;

      if(!alnRanges?.length) return '';
      if(!alnMap || !idxMap || !idxMap.length) {
        console.log(`[indicesToSelection] ${compName}: indexMap or alnMap is empty. Cannot map selection. Returning ''.`);
        return '';
      }
      
      const resiSet = new Set();
      // 1. Convert alignment positions to a Set of residue numbers (resno)
      for (const r of alnRanges) {
        const a = Math.max(1, r.start), b = Math.min(alnMap.length, r.end);
        for (let p = a; p <= b; p++) { // p is alignment position (1-based)
          const alnPos = p - 1;
          const pdbTraversalIdx = alnMap[alnPos];
          if (pdbTraversalIdx !== -1) {
            const entry = idxMap[pdbTraversalIdx];
            if (entry) resiSet.add(entry.resi);
          }
        }
      }

      if(resiSet.size === 0) {
        console.log(`[indicesToSelection] ${compName}: No matching residues found for alignment ranges ${JSON.stringify(alnRanges)}`);
        return '';
      }

      // 2. Convert Set of residue numbers into NGL selection string
      const chainResiMap = new Map();
      for (const entry of idxMap) {
        if (resiSet.has(entry.resi)) {
          const chain = entry.chain;
          if (!chainResiMap.has(chain)) {
            chainResiMap.set(chain, new Set());
          }
          chainResiMap.get(chain).add(entry.resi);
        }
      }

      if(chainResiMap.size === 0) {
        console.log(`[indicesToSelection] ${compName}: resiSet had items but chainResiMap is empty. This is a bug.`);
        return '';
      }

      const chainParts = [];
      for (const [chain, resiSetForChain] of chainResiMap.entries()) {
        if (resiSetForChain.size === 0) continue;
        const list = Array.from(resiSetForChain).sort((x,y)=>x-y);
        const resiParts = [];
        let s=list[0], prev=list[0];
        for(let i=1;i<list.length;i++){
          if(list[i] !== prev+1){ 
            resiParts.push(s === prev ? `${s}` : `${s}-${prev}`); 
            s = list[i]; 
          }
          prev = list[i];
        }
        resiParts.push(s === prev ? `${s}` : `${s}-${prev}`);
        
        const chainSelector = chain === '' ? '' : `:${chain} and `;
        const resiString = resiParts.join(' or ');
        chainParts.push(`(${chainSelector}(${resiString}))`);
      }

      if (chainParts.length === 0) return '';
      
      const finalSelection = `(polymer and (${chainParts.join(' or ')}))`;
      // console.log(`[indicesToSelection] ${compName}: Built selection: ${finalSelection}`); // DEBUG
      return finalSelection;
    }

    // -----------------------------
    // NEW: Centralized function to toggle visibility
    // -----------------------------
    function toggleProteinVisibility(name) {
        const index = state.files.findIndex(f => f.name === name);
        if (index === -1) {
            console.warn(`[ToggleVisibility] Could not find file data for name: ${name}`);
            return;
        }

        const fileData = state.files[index];
        fileData.active = !fileData.active;
        const isActive = fileData.active;
        console.log(`[ToggleVisibility] ${name} (index ${index}) active: ${isActive}`);

        // 1. Toggle NGL component
        state.components[index]?.setVisibility(isActive);

        // 2. Toggle Tree node
        // UPDATED: Now supports multiple nodes with same name (if tree has duplicates)
        document.querySelectorAll(`#tree-container [data-name="${name}"]`).forEach(node => {
            node.classList.toggle('line-through', !isActive);
        });

        // 3. Toggle Sequence label
        const seqLabel = document.querySelector(`#align-container .label[title="${name}"]`);
        if (seqLabel) {
            seqLabel.style.color = isActive ? lastColor(index) : '#111';
        }

        // 4. Re-apply 3D selection
        applyRangesTo3D();
    }


    // -----------------------------
    // Alignment panel (NEW: with scores)
    // -----------------------------
    function getScoreColor(score) {
      if (score === -1 || score === undefined || score === null) return '#f9fafb'; // bg-gray-50
      // Map score from -1..1 to percent 0..1
      const percent = (score + 1) / 2;
      // Map percent 0..1 to hue 240 (blue) .. 0 (red)
      const hue = 240 - (percent * 240);
      // Use HSL for an even color scale
      return `hsl(${hue}, 80%, 75%)`;
    }

    // NEW: Function to render the tree from JSON
    function renderTree(treeString) {
        console.log(`[renderTree] Rendering tree: ${treeString}`);
        if (!ui.treeContainer) return;
        ui.treeContainer.innerHTML = ''; // Clear old tree

        try {
            const tree = parseNewick(treeString);
            const dom = renderTreeNodes(tree);
            ui.treeContainer.appendChild(dom);
        } catch (e) {
            console.error('[renderTree] Failed to parse or render Newick string:', e);
            ui.treeContainer.textContent = 'Could not render tree. Invalid format.';
        }
    }

    // NEW: Simple recursive Newick parser
    function parseNewick(text) {
        let index = 0;
        function parse() {
            if (text[index] === '(') {
                index++;
                const node = { children: [] };
                while (text[index] !== ')') {
                    node.children.push(parse());
                    if (text[index] === ',') {
                        index++;
                    }
                }
                index++; // Skip ')'
                // Read node name/label after ')'
                node.name = readName();
                return node;
            } else {
                return { name: readName() };
            }
        }
        function readName() {
            let name = '';
            while (text[index] !== ',' && text[index] !== ')' && text[index] !== ';' && index < text.length) {
                name += text[index];
                index++;
            }
            // Ignore branch lengths, etc.
            if (name.includes(':')) {
                name = name.substring(0, name.indexOf(':'));
            }
            return name.trim();
        }
        return parse();
    }

    // NEW: Recursive function to build HTML tree
    function renderTreeNodes(node) {
        if (!node) return null;

        if (node.name && (!node.children || node.children.length === 0)) {
            // This is a leaf node
            const li = document.createElement('li');
            const span = document.createElement('span');
            span.className = 'tree-node';
            span.textContent = node.name;
            span.dataset.name = node.name;

            // Check initial active state
            const fileData = state.files.find(f => f.name === node.name);
            if (fileData && !fileData.active) {
                span.classList.add('line-through');
            }

            span.addEventListener('click', () => {
                toggleProteinVisibility(node.name);
            });
            li.appendChild(span);
            return li;
        }

        if (node.children) {
            // This is an internal node
            const ul = document.createElement('ul');
            if (node.name) {
                // If the internal node has a name, add it as a non-clickable label
                const label = document.createElement('li');
                label.textContent = node.name;
                label.style.opacity = '0.5';
                ul.appendChild(label);
            }
            node.children.forEach(child => {
                ul.appendChild(renderTreeNodes(child));
            });
            return ul;
        }
        return document.createDocumentFragment(); // Return empty if node is weird
    }

    function renderAlignment(){
      console.log('[renderAlignment] Starting render...');
      ui.alignContainer.innerHTML='';
      const table = document.createElement('div');
      table.className='space-y-3';

      // --- 1. Render protein sequences ---
      for(let i=0;i<state.sequences.length;i++){
        const seq = state.sequences[i] || '';
        const row = document.createElement('div');
        row.className='row seq flex items-start gap-3';

        // Label (colored like structure; black if hidden)
        const label = document.createElement('div');
        label.className='label';
        label.title = state.files[i]?.name || `Protein ${i+1}`;
        label.textContent = (state.files[i]?.name || `Protein ${i+1}`);
        label.style.color = state.files[i]?.active ? lastColor(i) : '#111';
        label.style.cursor = 'pointer';
        label.addEventListener('click', ()=>{ 
            // UPDATED: Use centralized function
            toggleProteinVisibility(state.files[i]?.name);
        });
        row.appendChild(label);

        // Sequence line
        const line = document.createElement('div');
        line.className='seq';
        for(let pos=1; pos<=state.maxLen; pos++){
          const span = document.createElement('span');
          span.className='cell';
          span.dataset.pos=String(pos);
          span.dataset.protein=String(i);
          span.textContent = seq[pos-1] || '-';
          // Color cell by score
          const score = state.scores[pos-1];
          span.style.backgroundColor = getScoreColor(score);
          if (Math.abs(score) > 0.7) span.style.color = '#fff'; // Contrast
          
          line.appendChild(span);
        }
        row.appendChild(line);

        // Right index (length of gapped sequence is maxLen)
        const idxR = document.createElement('div'); 
        idxR.className='index'; 
        // Show length of *ungapped* seq
        const ungappedLen = state.indexMaps[i]?.length || 0;
        idxR.textContent = String(ungappedLen); 
        row.appendChild(idxR);

        table.appendChild(row);
      }

      // --- 2. Render Score row ---
      const sep = document.createElement('div'); sep.className='gridline'; table.appendChild(sep);
      const scoreRow = document.createElement('div');
      scoreRow.className='row seq flex items-start gap-3';
      
      const scoreLabel = document.createElement('div');
      scoreLabel.className='label'; scoreLabel.textContent = "Score";
      scoreRow.appendChild(scoreLabel);

      const scoreLine = document.createElement('div');
      scoreLine.className='seq';
      for(let pos=1; pos<=state.maxLen; pos++){
        const score = state.scores[pos-1];
        const span = document.createElement('span');
        span.className='cell score-cell'; // Special class
        span.dataset.pos=String(pos);
        
        // --- FIX for score display ---
        let scoreText = '-';
        const scoreVal = state.scores[pos-1]; // Use a different var name
        if (scoreVal !== -1 && scoreVal !== undefined && scoreVal !== null) {
            // UPDATED: Multiply by 100 and round
            scoreText = String(Math.round(scoreVal * 100));
        }
        span.textContent = scoreText;
        // --- END FIX ---

        span.style.backgroundColor = getScoreColor(scoreVal); // Use original score for color
        if (Math.abs(scoreVal) > 0.7) span.style.color = '#fff'; // Use original score for contrast
        scoreLine.appendChild(span);
      }
      scoreRow.appendChild(scoreLine);
      table.appendChild(scoreRow);


      ui.alignContainer.appendChild(table);
      attachColumnSelectionHandlers();
      repaintRanges();
      console.log('[renderAlignment] Render complete.');
    }

    function lastColor(idx){
      const scale = state.colorScales[idx % state.colorScales.length];
      return scale[scale.length-1];
    }

    // -----------------------------
    // Column-wise selection (dblclick->drag->click)
    // -----------------------------
    function attachColumnSelectionHandlers(){
      const container = ui.alignContainer;
      container.onmousemove = null; container.onclick = null; container.ondblclick=null;

      container.ondblclick = (e)=>{
        const cell = e.target.closest('.cell'); if(!cell) return;
        state.selecting.active = true;
        state.selecting.start = Number(cell.dataset.pos);
        state.selecting.end = state.selecting.start;
        paintDrag();
      };
      container.onmousemove = (e)=>{
        if(!state.selecting.active) return;
        const cell = e.target.closest('.cell'); if(!cell) return;
        state.selecting.end = Number(cell.dataset.pos);
        paintDrag();
      };
      container.onclick = ()=>{
        if(!state.selecting.active) return;
        state.selecting.active = false;
        commitDrag();
      };
    }

    function paintDrag(){
      const {start,end} = state.selecting;
      const a = Math.min(start,end), b = Math.max(start,end);
      document.querySelectorAll('.cell').forEach(el=>{
        const pos = Number(el.dataset.pos);
        el.classList.toggle('sel', pos>=a && pos<=b);
      });
    }

    // This is now simple: it works on ALIGNMENT POSITIONS
    function commitDrag(){
      const {start,end} = state.selecting;
      const a = Math.min(start,end), b = Math.max(start,end);
      
      const newRange = {start: a, end: b};
      console.log(`[commitDrag] User dragged alignment positions ${a}-${b}`);
      
      state.ranges = mergeRanges([...state.ranges, newRange]);
      ui.rangesInput.value = rangesToText(state.ranges);
      applyRangesTo3D();
      
      state.selecting = { active:false, start:-1, end:-1 };
      repaintRanges(); // Repaint with the final merged ranges
    }

    // -----------------------------
    // Range management + I/O
    // (These functions now operate on ALIGNMENT POSITIONS)
    // -----------------------------
    
    // NEW: Helper to convert a list of numbers to ranges
    function listToRanges(list) {
      if (!list.length) return [];
      const sorted = [...new Set(list)].sort((a, b) => a - b);
      const ranges = [];
      let start = sorted[0], end = sorted[0];
      for (let i = 1; i < sorted.length; i++) {
        if (sorted[i] === end + 1) {
          end = sorted[i];
        } else {
          ranges.push({ start, end });
          start = sorted[i];
          end = sorted[i];
        }
      }
      ranges.push({ start, end }); // Push the last range
      return ranges;
    }

    function mergeRanges(arr){
      const a = arr.map(x=>({start:x.start, end:x.end})).sort((x,y)=>x.start-y.start);
      const out=[]; for(const r of a){
        if(!out.length || r.start>out[out.length-1].end+1){ out.push({start:r.start,end:r.end}); }
        else { out[out.length-1].end = Math.max(out[out.length-1].end, r.end); }
      } return out;
    }

    function rangesToText(arr){ return arr.map(r=> r.start===r.end? `${r.start}` : `${r.start}-${r.end}`).join(', '); }

    function textToRanges(txt){
      const out=[]; const s=(txt||'').split(',');
      for(const tok of s){
        const t = tok.trim(); if(!t) continue;
        const m = t.match(/^(\d+)(?:-(\d+))?$/); if(!m) continue;
        const a = parseInt(m[1],10); const b = m[2]? parseInt(m[2],10): a;
        if(Number.isFinite(a) && Number.isFinite(b)) out.push({start:Math.min(a,b), end:Math.max(a,b)});
      }
      return mergeRanges(out);
    }

    ui.rangesInput?.addEventListener('change', ()=>{
      state.ranges = textToRanges(ui.rangesInput.value);
      console.log('[rangesInput] Text changed, new ranges:', JSON.stringify(state.ranges));
      repaintRanges();
      applyRangesTo3D();
    });

    // This is correct, as ranges are alignment positions
    function repaintRanges(){
      document.querySelectorAll('.cell.sel').forEach(el=> el.classList.remove('sel'));
      if(state.ranges.length===0) return;
      for(const r of state.ranges){
        const a=r.start, b=r.end;
        document.querySelectorAll('.cell').forEach(el=>{
          const p=Number(el.dataset.pos);
          if(p>=a && p<=b) el.classList.add('sel');
        });
      }
    }

    function applyRangesTo3D(){
      console.log('[APPLY 3D] Applying ranges:', JSON.stringify(state.ranges));
      const hasSel = state.ranges.length>0;

      for(let i=0;i<state.components.length;i++){
        const comp = state.components[i]; if(!comp) continue;
        const compName = state.files[i]?.name || `Comp ${i}`;

        if(state.files[i]?.active===false){
          console.log(`[APPLY 3D] Skipping ${compName} (inactive)`);
          // Ensure hidden reps stay hidden
          setRepVisibility(comp, { full:false, sel:false, dim:false });
          continue;
        }
        
        const sel = indicesToSelection(i, state.ranges);
        // console.log(`[APPLY 3D] ${compName}: Generated NGL selection string: "${sel}"`); // Verbose

        if(hasSel){
          setRepVisibility(comp, { full:false, sel:true, dim:true });

          if (sel && sel.trim()) {
            // *** FIX FOR DISAPPEARING RESIDUES (Nov 11) ***
            // The dim_rest rep *always* shows the whole polymer.
            // The plddt_selected rep (at full opacity) is drawn *on top* of the dim one.
            // This provides context for the cartoon renderer, fixing boundary artifacts.
            comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection(sel);
            comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('polymer'); // <-- THIS IS THE FIX
          } else {
            console.log(`[APPLY 3D] ${compName}: No valid selection. SETTING 'plddt_selected' to 'none', 'dim_rest' to 'polymer'`);
            comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection('none');
            comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('polymer');
          }
        } else {
          // console.log(`[APPLY 3D] ${compName}: No ranges selected. Reverting to 'full' view.`); // Verbose
          setRepVisibility(comp, { full:true, sel:false, dim:false });
          comp.reprList.find(r=>r.name==='plddt_selected')?.setSelection('');
          comp.reprList.find(r=>r.name==='dim_rest')?.setSelection('');
        }
      }
    }

    // -----------------------------
    // Self-tests (help catch regressions)
    // -----------------------------
    (function selfTests(){
      console.log('[TEST] Running smoke tests…');
      console.assert(typeof NGL !== 'undefined', 'NGL available');
      console.assert(document.getElementById('viewport'), '#viewport exists');
      console.assert(typeof indicesToSelection === 'function', 'indicesToSelection exists');
      // Test: parse & merge ranges
      const t1 = textToRanges('1-5, 7, 6-10, 12-12');
      console.assert(rangesToText(t1) === '1-10, 12', 'merge/print ranges');
      
      // Test: mapAlignmentToPDB
      const pdbSeq = "VFPGA";
      const alnSeq = "--V-FP-G--A";
      const alnMap = mapAlignmentToPDB(pdbSeq, alnSeq);
      console.assert(alnMap.length === 11, 'map length test');
      console.assert(alnMap[2] === 0, 'map V test'); // V
      console.assert(alnMap[4] === 1, 'map F test'); // F
      console.assert(alnMap[5] === 2, 'map P test'); // P
      console.assert(alnMap[7] === 3, 'map G test'); // G
      console.assert(alnMap[10] === 4, 'map A test'); // A
      console.assert(alnMap[0] === -1, 'map gap test'); // -
      
      // Test: selection mapping with new maps
      state.indexMaps = [ Array.from({length:5}, (_,k)=>({chain:'A', resi:k+101})) ]; // V=101, F=102..
      state.alignmentMaps = [ alnMap ];
      // Select alignment positions 4-8 (which is -FP-G)
      // This should map to pdbTraversalIdx 1, 2, 3
      // Which maps to resi 102, 103, 104
      const selStr = indicesToSelection(0, [{start:4, end:8}]);
      console.assert(selStr === '(polymer and (:A and (102-104)))', 'indicesToSelection (alignment pos) test');
      
      state.indexMaps = []; state.alignmentMaps = []; // reset
      console.log('[TEST] OK');
    })();

    // -----------------------------
    // Init
    // -----------------------------
    (function init(){
      ui.btnClearSelection?.addEventListener('click', ()=>{ state.ranges=[]; ui.rangesInput.value=''; repaintRanges(); applyRangesTo3D(); });
      
      // NEW: Add listener for "Select by Score"
      ui.btnSelectByScore?.addEventListener('click', () => {
        const cutoffVal = parseFloat(ui.scoreCutoffInput.value);
        if (isNaN(cutoffVal)) {
            alert("Please enter a valid score cutoff (e.g., 90).");
            return;
        }
        const scoreThreshold = cutoffVal / 100.0; // Convert 90 to 0.9
        
        const positions = [];
        for(let i = 0; i < state.scores.length; i++) {
            const score = state.scores[i];
            if (score !== null && score !== undefined && score !== -1 && score >= scoreThreshold) {
            positions.push(i + 1); // 1-based alignment position
            }
        }

        if (positions.length === 0) {
            alert(`No positions found with score >= ${cutoffVal}`);
            state.ranges = []; // Clear selection
        } else {
            console.log(`[SelectByScore] Found ${positions.length} positions. First: ${positions[0]}`);
            state.ranges = listToRanges(positions);
        }
        
        // Update UI
        ui.rangesInput.value = rangesToText(state.ranges);
        repaintRanges();
        applyRangesTo3D();
      });

      console.log('[READY] App initialized');
    })();
  
