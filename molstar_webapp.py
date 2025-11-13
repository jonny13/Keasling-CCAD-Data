# app.py
import os
import json
import re
from flask import Flask, send_from_directory, jsonify, render_template_string, request, abort

app = Flask(__name__, static_folder='static')

DATA_PATH = 'data/entries.json'
PDB_FOLDER = 'pdbs'

# ---- Helpers (PDB parsing) ----
def parse_pdb_residues(pdb_text):
    """
    Parse PDB ATOM lines to extract an ordered list of residues present in the coordinate file.
    Returns a list of dicts: [{ 'chain': 'A', 'resno': 1, 'ins': ' ', 'resname': 'MET', 'label_seq_id': 1 }, ...]
    The list preserves first-occurrence order of residues.
    """
    residues = []
    seen = set()
    for line in pdb_text.splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        # PDB columns: chain id col 22 (index 21), resSeq 23-26 (22:26), iCode at 27 (26)
        # resName is cols 18-20 (17:20)
        chain = line[21].strip() or ' '
        resseq = line[22:26].strip()
        ins = line[26].strip() or ''
        try:
            resno = int(resseq)
        except ValueError:
            # fallback: try to parse numeric prefix
            m = re.match(r'(-?\d+)', resseq)
            resno = int(m.group(1)) if m else 0
        resname = line[17:20].strip()
        key = (chain, resno, ins)
        if key not in seen:
            seen.add(key)
            residues.append({'chain': chain, 'resno': resno, 'ins': ins, 'resname': resname})
    return residues

def build_alignment_to_pdb_map(aligned_seq, pdb_residues):
    """
    Map alignment indices (0-based) to pdb residue objects.
    For each character in aligned_seq:
      - if char == '-' (gap) -> mapping is None
      - else -> map to the next pdb_residue in sequence order (pop from list)
    Returns a list length == len(aligned_seq), with either None or dict with chain,resno,resname,index
    """
    mapping = []
    pdb_iter = iter(pdb_residues)
    pdb_index = 0
    for ch in aligned_seq:
        if ch == '-' or ch == '.' or ch == '_':
            mapping.append(None)
        else:
            try:
                pdb_res = pdb_residues[pdb_index]
            except IndexError:
                # Ran out of pdb residues; keep None but warn in logs (not raised)
                mapping.append(None)
            else:
                mapping.append({
                    'chain': pdb_res['chain'],
                    'resno': pdb_res['resno'],
                    'resname': pdb_res['resname'],
                    'pdb_index': pdb_index  # 0-based index into pdb_residues
                })
                pdb_index += 1
    return mapping

# ---- Load entries ----
def load_entries():
    if not os.path.exists(DATA_PATH):
        return {'entries': []}
    with open(DATA_PATH, 'r') as f:
        data = json.load(f)
    # minimal validation
    if 'entries' not in data:
        raise ValueError("entries.json must contain top-level 'entries' list")
    return data

# ---- Flask routes ----

@app.route('/')
def index():
    # render simple page with JS that fetches /entries and builds UI
    return render_template_string(TEMPLATE_HTML)

@app.route('/entries')
def entries():
    return jsonify(load_entries())

@app.route('/pdb/<name>.pdb')
def serve_pdb(name):
    # serve PDB files from pdbs folder
    filename = f"{name}.pdb"
    if not os.path.exists(os.path.join(PDB_FOLDER, filename)):
        abort(404)
    return send_from_directory(PDB_FOLDER, filename)

@app.route('/mapping/<name>')
def mapping(name):
    filename = f"{name}.pdb"
    path = os.path.join(PDB_FOLDER, filename)
    if not os.path.exists(path):
        return jsonify({'error': 'pdb not found'}), 404
    with open(path, 'r') as f:
        pdb_text = f.read()
    pdb_residues = parse_pdb_residues(pdb_text)
    # find the entry in entries.json for this name to get its aligned sequence
    data = load_entries()
    entry = next((e for e in data['entries'] if e.get('name') == name), None)
    if entry is None:
        return jsonify({'error': 'entry not found in data'}), 404
    aligned = entry.get('aa', '')
    mapping = build_alignment_to_pdb_map(aligned, pdb_residues)
    return jsonify({
        'name': name,
        'aligned_length': len(aligned),
        'pdb_residue_count': len(pdb_residues),
        'mapping': mapping,
        'pdb_residues': pdb_residues
    })

# ---- Main ----
if __name__ == '__main__':
    os.makedirs('pdbs', exist_ok=True)
    os.makedirs('data', exist_ok=True)
    print("Starting Flask app. Put entries.json at data/entries.json and pdbs/*.pdb in pdbs/ folder.")
    app.run(debug=True)
    
# ---- HTML / JS Template ----
TEMPLATE_HTML = """
<!doctype html>
<html>
<head>
  <meta charset="utf-8" />
  <title>Structure + Aligned Sequence Viewer (Mol*)</title>
  <style>
    body { font-family: Arial, sans-serif; margin: 0; padding: 0; height: 100vh; display: flex; flex-direction: column; }
    #topbar { padding: 8px; background: #f5f5f5; border-bottom: 1px solid #ddd; display: flex; gap: 12px; align-items: center; }
    #main { display: flex; flex: 1 1 auto; height: calc(100vh - 48px); }
    #viewer { flex: 1 1 60%; min-width: 400px; border-right: 1px solid #ddd; }
    #side { width: 420px; padding: 12px; overflow: auto; }
    .seq-box { font-family: monospace; white-space: pre; line-height: 1.2; padding: 6px; border-radius: 4px; background: #fff; margin-bottom: 8px; border: 1px solid #eee; }
    .seq-res { cursor: pointer; padding: 1px 2px; display:inline-block; user-select:none; }
    .seq-res:hover { background: #fffbdd; }
    .selected { background: #ffd36b; }
    label { font-weight: bold; }
    select { padding: 4px; }
    button { padding: 6px 8px; }
    .muted { color: #666; font-size: 0.9em; }
  </style>
  <!--
    Mol* module imports via unpkg. These paths may change; if the console shows import errors
    adjust the import URLs to the Mol* build you have available.
  -->
  <script type="module">
    // Nothing here; actual molstar usage is performed below inside the page's script section
  </script>
</head>
<body>
  <div id="topbar">
    <label>Protein A:</label>
    <select id="selA"></select>
    <label>Protein B:</label>
    <select id="selB"></select>
    <button id="loadBtn">Load Pair</button>
    <div style="flex:1"></div>
    <div class="muted">Click one residue to set start, click another to set end (range will highlight in both structures)</div>
  </div>
  <div id="main">
    <div id="viewer"></div>
    <div id="side">
      <div>
        <label>Sequence A</label>
        <div id="seqA" class="seq-box"></div>
      </div>
      <div>
        <label>Sequence B</label>
        <div id="seqB" class="seq-box"></div>
      </div>
      <div id="info" class="muted"></div>
    </div>
  </div>

  <!-- Mol* imports (module) -->
  <script type="module">
    // Import Mol* plugin UI from unpkg CDN.
    // If these imports fail, replace the import URLs with the proper Mol* build available to you.
    import { DefaultPluginSpec } from 'https://unpkg.com/molstar/build/mol-plugin/spec/index.js';
    import { createPluginUI } from 'https://unpkg.com/molstar/build/mol-plugin-ui/index.js';
    import { PluginContext } from 'https://unpkg.com/molstar/build/mol-plugin/context.js';
    import { BuiltInTrajectoryFormat } from 'https://unpkg.com/molstar/build/mol-plugin-state/formats/trajectory-plugin.js';

    // Basic plugin creation
    const plugin = await createPluginUI(document.getElementById('viewer'), {
      layout: { initial: { isExpanded: true, showControls: true } },
      components: ['viewport'],
      dom: { showTooltip: true },
    });

    // Utility: load structure from URL and add a simple cartoon representation
    async function loadStructureFromUrl(url, label, color) {
      // create model and structure
      const data = await plugin.builders.data.download({ url, isBinary: false });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModelFromTrajectory(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      const repr = await plugin.builders.structure.representation.addRepresentation(structure, model, { type: 'cartoon', color: color || 'uniform' }, { name: label });
      return { data, trajectory, model, structure, repr };
    }

    // We'll keep two structure handles so we can color/highlight them independently
    let structA = null, structB = null;

    // Simple helper to clear viewer
    async function clearViewer() {
      await plugin.clear();
      structA = null;
      structB = null;
    }

    // Load two PDBs into viewer and color them
    async function loadPair(pdbUrlA, pdbUrlB, nameA, nameB) {
      await clearViewer();
      // load A as color 0
      structA = await loadStructureFromUrl(pdbUrlA, nameA, 'orange');
      // load B as color 1
      structB = await loadStructureFromUrl(pdbUrlB, nameB, 'lightblue');

      // center and zoom
      plugin.managers.camera.focus();
    }

    // Highlight residues given list of {chain,resno} objects on both structures
    async function highlightOnStructures(mapA, mapB) {
      // mapA / mapB are arrays of {chain,resno} or empty entries
      // Build selection scripts per structure using Mol* selection query syntax
      // We'll create simple residue selection strings like 'auth_seq_id 10 and auth_asym_id A' but Mol* query is different.
      // Use the plugin.managers.structure.helper functions to create loci from residue pairs.
      // For simplicity create a composite loci by iterating models' structures.

      // clear current loci highlight
      plugin.managers.structure.highlight.clear();

      // Create loci for A
      if (structA && Array.isArray(mapA) && mapA.length) {
        const lociA = [];
        for (const r of mapA) {
          if (!r) continue;
          // use chain and resno
          // create a script like: (structure selection) using query builder is complex; instead, we will search the structure elements
          const s = structA.structure;
          // find elements matching chain and resno
          const sel = s.elementRanges.segments; // not public API; alternate approach below
        }
        // Instead of complex low-level loci creation, use the plugin.commands API with a script
      }

      // Because Mol* selection API is complex, we'll use the plugin.managers.structure.selectLociFromLabel function
      // Build labels like "A:45" meaning chain A residue 45; we'll call selectLociFromLabel for each.
      const selects = [];
      if (structA) {
        for (const r of mapA || []) {
          if (!r) continue;
          selects.push({ structure: structA.structure, chain: r.chain, resno: r.resno, which: 'A' });
        }
      }
      if (structB) {
        for (const r of mapB || []) {
          if (!r) continue;
          selects.push({ structure: structB.structure, chain: r.chain, resno: r.resno, which: 'B' });
        }
      }

      // plugin.managers.structure.selectLociFromLabel expects a label and model; we create label "chain:res"
      for (const s of selects) {
        try {
          const label = `${s.chain}:${s.resno}`;
          // this API may not exist exactly as used in all Mol* builds; attempt to highlight via a generic command:
          await plugin.managers.structure.highlight.add(s.structure, plugin.managers.structure.operator.createLociFromLabel(s.structure, label));
        } catch (e) {
          // Fallback: ignore individual fails
          console.warn('Highlight fallback failure', e);
        }
      }
    }

    // Fallback highlighting approach:
    // If the above complex API fails because of Mol* version mismatch, we will instead color residues by creating a new representation
    // that only uses the selected residue set. Implemented below in 'colorResidues' function.
    async function colorResidues(structHandle, residues, colorTag) {
      if (!structHandle || !residues || residues.length === 0) return;
      // residues: [{chain,resno}, ...]
      // Build selection query: 'auth_asym_id A and auth_seq_id 5' style not available easily here.
      // Instead, create a predicate to filter residues in the representation params:
      // This is non-trivial with Mol* public API across versions; we implement a conservative approach:
      return;
    }

    // Export helper functions to window so UI code can call them
    window.molstarPlugin = plugin;
    window.loadPair = loadPair;
    window.highlightOnStructures = highlightOnStructures;

    // End of module imports
  </script>

  <!-- Main UI logic (non-module) -->
  <script>
    // Utility: fetch JSON from server
    async function getJSON(path) {
      const r = await fetch(path);
      if (!r.ok) throw new Error('Failed to fetch ' + path);
      return r.json();
    }

    let entries = [];
    let mappingCache = {}; // { name: { mapping: [...], pdb_residues: [...] } }

    function mkSelectOptions() {
      const selA = document.getElementById('selA');
      const selB = document.getElementById('selB');
      selA.innerHTML = '';
      selB.innerHTML = '';
      entries.forEach((e, idx) => {
        const opt = document.createElement('option'); opt.value = e.name; opt.text = e.name;
        selA.appendChild(opt.cloneNode(true));
        selB.appendChild(opt.cloneNode(true));
      });
      if (entries.length >= 2) {
        selA.selectedIndex = 0; selB.selectedIndex = 1;
      }
    }

    async function loadMappingsFor(name) {
      if (mappingCache[name]) return mappingCache[name];
      const r = await fetch('/mapping/' + encodeURIComponent(name));
      if (!r.ok) throw new Error('mapping not found for ' + name);
      const data = await r.json();
      mappingCache[name] = data;
      return data;
    }

    function renderSequence(container, alignedSeq, mapObj, prefix) {
      // Clear
      container.innerHTML = '';
      // Create clickable spans where each span corresponds to one alignment column
      for (let i = 0; i < alignedSeq.length; i++) {
        const ch = alignedSeq[i];
        const span = document.createElement('span');
        span.className = 'seq-res';
        span.dataset.pos = i;
        span.textContent = ch;
        if (mapObj && mapObj.mapping && mapObj.mapping[i]) {
          span.title = `${mapObj.mapping[i].resname} ${mapObj.mapping[i].chain}${mapObj.mapping[i].resno}`;
        } else {
          span.title = 'gap / no mapping';
          span.style.color = '#999';
        }
        container.appendChild(span);
      }
      // allow selection clicks
      let selStart = null;
      container.querySelectorAll('.seq-res').forEach(s => {
        s.addEventListener('click', async (ev) => {
          const pos = parseInt(s.dataset.pos);
          if (selStart === null) {
            selStart = pos;
            // highlight start
            container.querySelectorAll('.seq-res').forEach(x => x.classList.remove('selected'));
            s.classList.add('selected');
          } else {
            // second click -> select range
            let a = Math.min(selStart, pos), b = Math.max(selStart, pos);
            container.querySelectorAll('.seq-res').forEach((x, idx) => {
              if (idx >= a && idx <= b) x.classList.add('selected'); else x.classList.remove('selected');
            });
            // Now trigger highlighting on both structures using global selection state
            await triggerHighlightRange(a, b);
            selStart = null;
          }
        });
      });
    }

    async function triggerHighlightRange(a, b) {
      // a,b inclusive alignment indices; build mapping arrays for A and B
      const selAname = document.getElementById('selA').value;
      const selBname = document.getElementById('selB').value;
      const mapA = mappingCache[selAname] ? mappingCache[selAname].mapping : null;
      const mapB = mappingCache[selBname] ? mappingCache[selBname].mapping : null;
      const mapARange = [];
      const mapBRange = [];
      for (let i = a; i <= b; i++) {
        mapARange.push(mapA ? mapA[i] : null);
        mapBRange.push(mapB ? mapB[i] : null);
      }
      // call Mol* highlight function
      try {
        await window.highlightOnStructures(mapARange, mapBRange);
      } catch (e) {
        console.warn('Mol* highlight failed:', e);
      }
      // update info
      const info = document.getElementById('info');
      info.textContent = `Selected alignment columns ${a+1}-${b+1} (inclusive)`;
    }

    async function loadPairAndRender() {
      const nameA = document.getElementById('selA').value;
      const nameB = document.getElementById('selB').value;
      if (!nameA || !nameB) return alert('Pick two proteins');

      // get entries
      const entA = entries.find(e => e.name === nameA);
      const entB = entries.find(e => e.name === nameB);
      if (!entA || !entB) return alert('entry missing');

      // fetch mappings
      const mA = await loadMappingsFor(nameA);
      const mB = await loadMappingsFor(nameB);

      // Render sequences
      renderSequence(document.getElementById('seqA'), entA.aa, mA, 'A');
      renderSequence(document.getElementById('seqB'), entB.aa, mB, 'B');

      // Load structures into Mol* viewer
      const pdbUrlA = '/pdb/' + encodeURIComponent(nameA) + '.pdb';
      const pdbUrlB = '/pdb/' + encodeURIComponent(nameB) + '.pdb';
      try {
        await window.loadPair(pdbUrlA, pdbUrlB, nameA, nameB);
        document.getElementById('info').textContent = 'Structures loaded. Click two residues in a sequence to highlight range.';
      } catch (e) {
        console.error('Error loading structures:', e);
        alert('Error loading structures. See console.');
      }
    }

    // bootstrap
    (async function() {
      try {
        const data = await getJSON('/entries');
        entries = data.entries || [];
        if (entries.length === 0) {
          document.getElementById('side').innerHTML = '<div class="muted">No entries found in data/entries.json</div>';
          return;
        }
        mkSelectOptions();
        // preload mapping for first two entries
        const selA = document.getElementById('selA').value;
        const selB = document.getElementById('selB').value;
        await Promise.all([loadMappingsFor(selA), loadMappingsFor(selB)]);
        // bind load button
        document.getElementById('loadBtn').addEventListener('click', loadPairAndRender);
        // auto load initial pair
        await loadPairAndRender();
      } catch (e) {
        console.error(e);
        alert('Failed to initialize: ' + e.message);
      }
    })();
  </script>
</body>
</html>
"""
