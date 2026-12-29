'use strict';
/* Protein half-life explorer. Two studies, never averaged or ranked together.
   Loaded up front: data/measurements.csv (Li 2021, one row per protein x cell line) and
   data/zecha2018.csv (Zecha 2018, one row per protein group in HeLa). Fetched a shard at a time as
   proteins are selected: data/tc/NN.json (Li time courses), data/tcz/NN.json (Zecha label curves)
   and data/fn/NN.json (protein descriptions). data/go.json holds the ontology. All text from data goes in through textContent. */
(() => {
  // The first N_LI samples are Li 2021; the last is Zecha 2018. A row's `cells` follows this order.
  const LINES = ['U2OS', 'HEK293T', 'HCT116', 'RPE1', 'HeLa'];
  const N_LI = 4, HELA = 4;
  const LI_LINES = LINES.slice(0, N_LI);
  const studyOf = line => (line === HELA ? 'Zecha 2018' : 'Li 2021');
  const TP = [0, 0, 0, 0, 1, 1, 2, 2, 4, 4, 6, 6, 8, 8, 8, 8]; // hours for each of the 16 channels
  const TIMES = [0, 1, 2, 4, 6, 8];
  const CUTOFF = 8;                                  // Li 2021's short-lived cutoff; Zecha defines none
  const Z_TIMES = [0, 1, 3, 6, 10, 16, 24, 34, 48];  // Zecha 2018 pulse times
  const Z_END = 48;
  const DEFAULT_SELECTION = 'P04637'; // TP53: shows short-lived, stabilised and undetected cases at once
  const NS = 'http://www.w3.org/2000/svg';

  const $ = (s, r = document) => r.querySelector(s);
  const svgEl = (tag, attrs, parent) => {
    const n = document.createElementNS(NS, tag);
    for (const k in attrs) n.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(n);
    return n;
  };
  const h = (tag, cls, text) => {
    const n = document.createElement(tag);
    if (cls) n.className = cls;
    if (text !== undefined) n.textContent = text;
    return n;
  };
  // Infinity is published data in Zecha 2018, not an error; see reading() and zReading().
  const fmtHl = v => (v === Infinity ? '∞' : v < 1 ? v.toFixed(2) : v < 100 ? v.toFixed(1) : Math.round(v).toLocaleString('en-US'));
  const pct = v => Math.round(v * 100) + '%';
  const nf = n => n.toLocaleString('en-US');
  const median = a => { const s = a.slice().sort((x, y) => x - y), k = s.length >> 1; return s.length % 2 ? s[k] : (s[k - 1] + s[k]) / 2; };

  // ---------- state ----------
  // `lines` is kept in the filter state and is always all of them: the per-cell-line buttons were
  // removed from the page, and the ranked curve's own menu is now the only cell-line control.
  const defaults = () => ({ mode: 'wide', q: '', lines: LINES.map(() => true), noIso: false });
  let f = defaults();
  let sort = { key: 'minhl', dir: 1 };
  let page = 0, pageSize = 25;
  let selected = DEFAULT_SELECTION;
  let tokens = [];

  let ROWS = [], byAcc = new Map(), byBase = new Map();

  // The table needs every measurement, but the decay curves and the description only ever
  // concern the one selected protein. Those two are split into SHARDS files by a hash of the
  // base accession and fetched when a protein is selected; shards already seen are kept.
  // The hash is duplicated in pipeline/export_web.py and pipeline/build_function.py.
  const SHARDS = 32;
  const tc = new Map();           // measurement id -> 16 values
  const tcz = new Map();          // Zecha measurement id -> [protein group, loss[][], gain[][]]
  const fn = new Map();           // base accession -> [name, blurb]
  const shardState = new Map();   // "tc:7" / "fn:7" -> Promise, or true once merged

  function shardOf(base) {
    let h = 2166136261;
    for (let i = 0; i < base.length; i++) {
      h ^= base.charCodeAt(i);
      h = Math.imul(h, 16777619) >>> 0;
    }
    return h % SHARDS;
  }

  function loadShard(kind, base) {
    const n = shardOf(base), key = kind + ':' + n;
    const have = shardState.get(key);
    if (have && have !== 'failed') return have === true ? Promise.resolve(true) : have;
    const name = String(n).padStart(2, '0');
    const p = fetch(`data/${kind}/${name}.json`)
      .then(r => { if (!r.ok) throw new Error(r.status); return r.json(); })
      .then(d => {
        if (kind === 'tc') for (const rec of d) tc.set(rec[0], rec.slice(1));
        else if (kind === 'tcz') for (const rec of d) tcz.set(rec[0], rec.slice(1));
        else for (const acc of Object.keys(d)) fn.set(acc, d[acc]);
        shardState.set(key, true);
        return true;
      })
      .catch(() => { shardState.set(key, 'failed'); return false; });
    shardState.set(key, p);
    return p;
  }

  const shardReady = (kind, base) => shardState.get(kind + ':' + shardOf(base)) === true;
  let view = [];

  // ---------- load ----------
  async function load() {
    const grid = $('#grid');
    grid.replaceChildren();
    const msg = h('caption', 'empty', 'Loading half-lives from two studies…');
    grid.append(msg);
    try {
      const texts = await Promise.all(['data/measurements.csv', 'data/zecha2018.csv'].map(async url => {
        const res = await fetch(url);
        if (!res.ok) throw new Error('HTTP ' + res.status);
        return res.text();
      }));
      parse(texts[0]);
      parseZecha(texts[1]);
      ROWS = Array.from(byAcc.values());
    } catch (e) {
      msg.textContent = 'The data could not be loaded (' + e.message + '). Reload the page to try again.';
      return;
    }
    init();
    fetch('data/go.json').then(r => r.json()).then(d => {
      // Members are stored as differences between successive indices; see build_go.py.
      for (const t of d.terms_delta) { let at = 0; t[3] = t[3].map(step => (at += step)); }
      goData = { accs: d.accs, terms: d.terms_delta };
      fillGoSelect();
    }).catch(() => {
      const sel = $('#goterm');
      sel.replaceChildren(h('option', '', 'Gene ontology terms could not be loaded'));
      sel.disabled = true;
    });
  }

  function rowFor(acc, gene) {
    let r = byAcc.get(acc);
    if (!r) {
      const base = acc.replace(/-\d+$/, '');
      r = { acc, base, gene, names: [], iso: base !== acc, cells: LINES.map(() => null), nsl: 0 };
      byAcc.set(acc, r);
      if (!byBase.has(base)) byBase.set(base, []);
      byBase.get(base).push(acc);
    }
    if (!r.gene && gene) r.gene = gene;
    return r;
  }
  const hasLi = r => r.cells.some((m, i) => m && i < N_LI);
  // The studies used UniProt releases four years apart, so one protein can carry two gene symbols.
  // Li's is displayed; a search matches either.
  const matches = (r, t) => r.gene.toLowerCase().startsWith(t) || r.acc.toLowerCase().startsWith(t) || r.names.some(n => n.startsWith(t));

  function parse(text) {
    const lines = text.split('\n');
    lines.shift();
    for (const ln of lines) {
      if (!ln) continue;
      const p = ln.split(',');
      const m = {
        id: +p[0], gene: p[1], acc: p[2], line: LINES.indexOf(p[3]),
        hl: p[4] === '' ? null : +p[4], r2: p[5] === '' ? null : +p[5], model: p[6],
        sl: p[7] === '1', npep: p[8] === '' ? null : +p[8], rem8: p[9] === '' ? null : +p[9],
      };
      const r = rowFor(m.acc, m.gene);
      r.cells[m.line] = m;
      if (m.sl) r.nsl++;
    }
  }

  function parseZecha(text) {
    const lines = text.split('\n');
    lines.shift();
    for (const ln of lines) {
      if (!ln) continue;
      const p = ln.split(','), genes = p[1] ? p[1].split(';') : [];
      const m = {
        id: +p[0], gene: genes[0] || '', acc: p[2], line: HELA, hl: p[3] === 'inf' ? Infinity : +p[3],
        t50: +p[4], npep: +p[5], ncurve: +p[6], nrep: +p[7], mixed: p[8].includes('m'), contam: p[8].includes('c'),
        r2: null, model: '', sl: false, rem8: null,
      };
      const r = rowFor(m.acc, m.gene);
      r.cells[HELA] = m;
      r.names = genes.map(g => g.toLowerCase());
    }
  }

  // ---------- filtering and sorting ----------
  // Every measurement of an enabled cell line shows. The table used to filter on half-life status
  // and defaulted to short-lived only, which hid 5 of every 6 fitted values and made a search for a
  // long-lived protein come back empty. Status is now shown per cell line in the row, not filtered on.
  function passesMeas(m) {
    return f.lines[m.line];
  }
  function passesRow(r) {
    if (f.noIso && r.iso) return false;
    if (goSet && !goSet.has(r.base)) return false;
    if (tokens.length && !tokens.some(t => matches(r, t))) return false;
    return true;
  }
  // The order the table opens in. No column shows it, so renderSortNote names it above the table.
  // Within Li 2021 only: a minimum across studies would compare two methods.
  function minHl(r) {
    let best = null;
    for (let i = 0; i < N_LI; i++) {
      const m = r.cells[i];
      if (f.lines[i] && m && m.hl !== null && (best === null || m.hl < best)) best = m.hl;
    }
    return best;
  }
  function sortValue(item, key) {
    if (f.mode === 'wide') {
      switch (key) {
        case 'gene': return item.gene ? item.gene.toLowerCase() : null;
        case 'acc': return item.acc;
        case 'minhl': return minHl(item);
        default: { const m = item.cells[+key]; return m ? m.hl : null; }
      }
    }
    switch (key) {
      case 'gene': return item.gene ? item.gene.toLowerCase() : null;
      case 'acc': return item.acc;
      case 'line': return item.line;
      case 'study': return studyOf(item.line);
      case 'model': return item.model || null;
      default: return item[key];
    }
  }
  function compute() {
    view = [];
    for (const r of ROWS) {
      if (!passesRow(r)) continue;
      if (f.mode === 'wide') {
        let any = false;
        for (let i = 0; i < LINES.length; i++) {
          const m = r.cells[i];
          if (m && passesMeas(m)) { any = true; }
        }
        if (any) view.push(r);
      } else {
        for (let i = 0; i < LINES.length; i++) {
          const m = r.cells[i];
          if (m && passesMeas(m)) view.push(m);
        }
      }
    }
    const dir = sort.dir;
    view.sort((a, b) => {
      const x = sortValue(a, sort.key), y = sortValue(b, sort.key);
      if (x === null && y === null) return a.acc < b.acc ? -1 : 1;
      if (x === null) return 1;
      if (y === null) return -1;
      if (x < y) return -dir;
      if (x > y) return dir;
      return a.acc < b.acc ? -1 : 1;
    });
  }

  // ---------- table ----------
  function hlNode(m) {
    if (!m) { const s = h('span', 'absent', '·'); s.title = 'Not detected in this cell line'; return s; }
    if (m.hl === null) { const s = h('span', 'none', 'none'); s.title = 'Detected, no half-life fitted'; return s; }
    if (m.line === HELA) {
      if (m.hl === Infinity) {
        const s = h('span', 'none', '∞');
        s.title = 'Published as infinite: the label was replaced no faster than the cells divided';
        return s;
      }
      const s = h('span', 'hl'), long = m.hl > Z_END;
      if (long) s.append(h('i', 'dot ring'));
      s.append(document.createTextNode(fmtHl(m.hl)));
      s.title = long ? 'Half-life longer than the 48 h experiment' : 'Half-life within the 48 h experiment';
      return s;
    }
    const s = h('span', 'hl' + (m.sl ? ' sl' : ''));
    s.append(h('i', 'dot ' + (m.sl ? 'filled' : 'ring')), document.createTextNode(fmtHl(m.hl)));
    s.title = m.sl ? 'Short-lived (8 h or less)' : 'Half-life above 8 h, extrapolated beyond the measured window';
    return s;
  }
  function columns() {
    if (f.mode === 'wide') {
      const cols = [{ key: 'gene', label: 'Gene' }, { key: 'acc', label: 'UniProt' }];
      LI_LINES.forEach((n, i) => { if (f.lines[i]) cols.push({ key: String(i), label: n, line: i, num: true }); });
      cols.push({ key: String(HELA), label: LINES[HELA], line: HELA, num: true, first: true });
      return cols;
    }
    return [
      { key: 'gene', label: 'Gene' }, { key: 'acc', label: 'UniProt' }, { key: 'study', label: 'Study' }, { key: 'line', label: 'Cell line' },
      { key: 'hl', label: 'Half-life (h)', num: true }, { key: 'rem8', label: 'Signal left at 8 h', num: true },
      { key: 'r2', label: 'R²', num: true }, { key: 'model', label: 'Fit' }, { key: 'npep', label: 'Peptides', num: true },
    ];
  }
  function geneCell(item) {
    const td = h('td', 'gene');
    td.append(document.createTextNode(item.gene || 'unnamed'));
    if (!item.gene) td.classList.add('muted');
    const base = item.acc.replace(/-\d+$/, '');
    if (base !== item.acc) { const t = h('span', 'iso', 'isoform ' + item.acc.split('-')[1]); t.title = 'Reported as a specific isoform'; td.append(t); }
    return td;
  }
  function renderSortNote(cols) {
    const c = cols.find(c => c.key === sort.key);
    $('#sortnote').textContent = !c ? 'Sorted by shortest Li 2021 half-life'
      : 'Sorted by ' + (f.mode === 'wide' && c.line !== undefined ? c.label + ' half-life' : c.label);
  }
  function renderGrid() {
    const grid = $('#grid');
    grid.replaceChildren();
    const cols = columns();
    renderSortNote(cols);
    const thead = h('thead'), trh = h('tr');
    if (f.mode === 'wide') {
      // Which study a number comes from, and by what method, sits on the table itself.
      const top = h('tr', 'studies');
      const blank = h('td'); blank.colSpan = 2; top.append(blank);
      const group = (span, name, method, cls) => {
        const th = h('th', cls); th.colSpan = span; th.scope = 'colgroup';
        th.append(h('b', '', name), h('span', '', method)); top.append(th);
      };
      group(cols.length - 3, 'Li 2021', 'cycloheximide chase, 8 h', '');
      group(1, 'Zecha 2018', 'pulsed SILAC, 48 h', 'first');
      thead.append(top);
    }
    for (const c of cols) {
      const th = h('th', (c.num ? 'num' : '') + (c.first ? ' first' : ''));
      th.scope = 'col';
      if (sort.key === c.key) th.setAttribute('aria-sort', sort.dir === 1 ? 'ascending' : 'descending');
      const b = h('button', 'sortbtn');
      b.type = 'button';
      if (c.line !== undefined) { const sw = h('span', 'swatch'); sw.style.setProperty('--c', `var(--c-${LINES[c.line]})`); b.append(sw); }
      b.append(document.createTextNode(c.label + (c.unit || '')));
      const arr = h('span', 'arr', sort.key === c.key && sort.dir === -1 ? '▼' : '▲');
      b.append(arr);
      b.addEventListener('click', () => {
        if (sort.key === c.key) sort.dir = -sort.dir; else { sort.key = c.key; sort.dir = 1; }
        page = 0; update(false);
      });
      th.append(b); trh.append(th);
    }
    thead.append(trh); grid.append(thead);

    const body = h('tbody');
    const slice = view.slice(page * pageSize, (page + 1) * pageSize);
    if (!slice.length) {
      const tr = h('tr'), td = h('td', 'empty', 'No entries match. Check the spelling in the search box, or clear the gene ontology term.');
      td.colSpan = cols.length; tr.append(td); body.append(tr);
    }
    for (const item of slice) {
      const tr = h('tr');
      tr.tabIndex = 0;
      const acc = item.acc;
      tr.dataset.acc = acc;
      tr.setAttribute('aria-selected', String(acc === selected));
      tr.append(geneCell(item));
      tr.append(h('td', 'acc', acc));
      if (f.mode === 'wide') {
        for (let i = 0; i < N_LI; i++) {
          if (!f.lines[i]) continue;
          const m = item.cells[i];
          const td = h('td', 'num' + (m && !passesMeas(m) ? ' dim' : ''));
          td.append(hlNode(m)); tr.append(td);
        }
        const tz = h('td', 'num first'); tz.append(hlNode(item.cells[HELA])); tr.append(tz);
      } else {
        tr.append(h('td', 'muted', studyOf(item.line)));
        const td = h('td'); const sw = h('span', 'swatch'); sw.style.setProperty('--c', `var(--c-${LINES[item.line]})`);
        td.append(sw, document.createTextNode(LINES[item.line])); tr.append(td);
        const t1 = h('td', 'num'); t1.append(hlNode(item)); tr.append(t1);
        tr.append(h('td', 'num', item.rem8 === null ? '' : pct(item.rem8)));
        tr.append(h('td', 'num', item.r2 === null ? '' : item.r2.toFixed(2)));
        tr.append(h('td', '', item.model || ''));
        tr.append(h('td', 'num', item.npep === null ? '' : String(item.npep)));
      }
      tr.addEventListener('click', () => choose(acc, true));
      tr.addEventListener('keydown', e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); choose(acc, true); } });
      body.append(tr);
    }
    grid.append(body);
  }
  function renderPager() {
    const p = $('#pager');
    p.replaceChildren();
    const total = view.length, pages = Math.max(1, Math.ceil(total / pageSize));
    page = Math.min(page, pages - 1);
    const from = total ? page * pageSize + 1 : 0, to = Math.min(total, (page + 1) * pageSize);
    p.append(h('span', '', `${nf(from)}–${nf(to)} of ${nf(total)}`));
    const prev = h('button', 'btn', 'Previous'); prev.type = 'button'; prev.disabled = page === 0;
    prev.addEventListener('click', () => { page--; renderGrid(); renderPager(); $('.tablecard').scrollIntoView({ block: 'nearest' }); });
    const next = h('button', 'btn', 'Next'); next.type = 'button'; next.disabled = page >= pages - 1;
    next.addEventListener('click', () => { page++; renderGrid(); renderPager(); $('.tablecard').scrollIntoView({ block: 'nearest' }); });
    p.append(prev, h('span', '', `Page ${page + 1} of ${nf(pages)}`), next);
    const sp = h('span', 'spacer'); p.append(sp);
    const lab = h('label', '', 'Rows per page '); const sel = h('select'); sel.id = 'psize'; sel.setAttribute('aria-label', 'Rows per page');
    [25, 50, 100].forEach(n => { const o = h('option', '', String(n)); o.value = n; if (n === pageSize) o.selected = true; sel.append(o); });
    sel.addEventListener('change', () => { pageSize = +sel.value; page = 0; renderGrid(); renderPager(); });
    lab.append(sel); p.append(lab);
  }


  // ---------- landscape: every protein ranked by half-life ----------
  // One curve per cell line (or one combined curve), x = rank as a percentage of the proteins
  // in that curve, y = half-life. Searched proteins are marked in red on top of the curves.
  // One study at a time: ranks and medians that mixed two methods would mean nothing.
  let lsStudy = 'li', lsMode = 'lines', lsScale = 'log';
  let goData = null, goTerm = '', goSet = null, goLabel = '';

  function setGoTerm(id) {
    goTerm = id;
    goSet = null; goLabel = '';
    if (goData && id) {
      const t = goData.terms.find(x => x[0] === id);
      if (t) { goSet = new Set(t[3].map(i => goData.accs[i])); goLabel = t[1]; }
    }
  }
  function fillGoSelect() {
    const sel = $('#goterm');
    sel.replaceChildren();
    const none = h('option', '', 'None — no term highlighted');
    none.value = '';
    sel.append(none);
    const groups = { P: 'Biological process', F: 'Molecular function', C: 'Cellular component' };
    for (const key of ['P', 'F', 'C']) {
      const og = document.createElement('optgroup');
      og.label = groups[key];
      let n = 0;
      for (const [id, nm, asp, mem] of goData.terms) {
        if (asp !== key) continue;
        const o = h('option', '', `${nm} (${nf(mem.length)})`);
        o.value = id;
        og.append(o); n++;
      }
      if (n) sel.append(og);
    }
    sel.disabled = false;
    sel.value = goTerm;
  }

  function fillModeSelect() {
    // Only cell lines that are switched on are offered, so the curve control and the
    // cell-line buttons can never disagree about what exists.
    const sel = $('#lsmode');
    sel.disabled = lsStudy === 'zecha';
    if (lsStudy === 'zecha') {     // one sample, so nothing to choose; lsMode keeps Li's setting
      sel.replaceChildren(h('option', '', 'HeLa'));
      return;
    }
    if (lsMode !== 'lines' && lsMode !== 'combined' && !f.lines[LINES.indexOf(lsMode)]) lsMode = 'lines';
    const on = LI_LINES.filter((n, i) => f.lines[i]);
    sel.replaceChildren();
    const add = (value, text) => { const o = h('option', '', text); o.value = value; sel.append(o); };
    add('lines', on.length > 1 ? `Separate curve per cell line (${on.length})` : `${on[0]} only`);
    if (on.length > 1) {
      add('combined', 'Combined — one point per protein');
      for (const n of on) add(n, `${n} only`);
    }
    sel.value = lsMode === 'lines' || sel.querySelector(`option[value="${lsMode}"]`) ? lsMode : 'lines';
    lsMode = sel.value;
  }

  function lsSeries() {
    const out = [];
    if (lsStudy === 'zecha') {
      const pts = [];
      for (const r of ROWS) {
        const m = r.cells[HELA];
        if (m && m.hl !== Infinity && !(f.noIso && r.iso)) pts.push({ r, acc: r.acc, base: r.base, gene: r.gene, hl: m.hl, n: 1 });
      }
      pts.sort((a, b) => a.hl - b.hl || (a.acc < b.acc ? -1 : 1));
      out.push({ name: 'HeLa', label: 'HeLa, Zecha 2018', pts });
    } else if (lsMode === 'combined') {
      const pts = [];
      for (const r of ROWS) {
        if (f.noIso && r.iso) continue;
        const hs = [];
        for (let i = 0; i < N_LI; i++) { const m = r.cells[i]; if (f.lines[i] && m && m.hl !== null) hs.push(m.hl); }
        if (hs.length) pts.push({ r, acc: r.acc, base: r.base, gene: r.gene, hl: median(hs), n: hs.length });
      }
      pts.sort((a, b) => a.hl - b.hl || (a.acc < b.acc ? -1 : 1));
      out.push({ name: null, label: 'All selected cell lines', pts });
    } else {
      LI_LINES.forEach((n, i) => {
        if (!f.lines[i]) return;
        if (lsMode !== 'lines' && lsMode !== n) return;   // a single cell line was chosen
        const pts = [];
        for (const r of ROWS) {
          if (f.noIso && r.iso) continue;
          const m = r.cells[i];
          if (m && m.hl !== null) pts.push({ r, acc: r.acc, base: r.base, gene: r.gene, hl: m.hl, n: 1 });
        }
        pts.sort((a, b) => a.hl - b.hl || (a.acc < b.acc ? -1 : 1));
        out.push({ name: n, label: n, pts });
      });
    }
    return out;
  }

  function lsHits(series) {
    // Points to mark in red: everything matching the search box, plus the selected protein.
    const hits = [];
    for (const s of series) {
      const n = s.pts.length;
      if (!n) continue;
      s.pts.forEach((p, k) => {
        const searched = tokens.length && tokens.some(t => matches(p.r, t));
        if (searched || (!tokens.length && p.acc === selected)) {
          hits.push({ s, p, pctX: n === 1 ? 50 : (k / (n - 1)) * 100, rank: k + 1, total: n, searched });
        }
      });
    }
    return hits;
  }

  // Put a protein in the search box and select it, as if the viewer had typed it themselves.
  function pickProtein(term, acc) {
    f.q = term;
    tokens = term.toLowerCase().split(/[\s,;]+/).filter(Boolean);
    $('#q').value = term;
    selected = acc;
    dStudy = lsStudy;   // a point clicked on one study's curve opens that study
    update();
    renderDetail();
    $('#detail').scrollIntoView({ block: 'nearest', behavior: 'smooth' });
  }

  function renderLandscape() {
    const box = $('#landscape');
    box.replaceChildren();
    const legend = $('#ls-legend'), note = $('#ls-note');
    legend.replaceChildren(); note.replaceChildren();

    const series = lsSeries().filter(s => s.pts.length > 1);
    if (!series.length) { box.append(h('p', 'muted', 'No fitted half-lives for the selected cell lines.')); return; }

    const hits = lsHits(series);
    const W = Math.max(320, box.clientWidth), H = 420, mg = { l: 56, r: 18, t: 14, b: 46 };
    const pw = W - mg.l - mg.r, ph = H - mg.t - mg.b;

    let lo = Infinity, hi = 0;
    series.forEach(s => { lo = Math.min(lo, s.pts[0].hl); hi = Math.max(hi, s.pts[s.pts.length - 1].hl); });
    const useLog = lsScale === 'log';
    const y0 = useLog ? Math.log10(Math.max(0.1, lo * 0.9)) : 0;
    // A handful of Zecha's half-lives run to thousands of hours and would flatten a linear axis, so
    // that axis stops at the 99th percentile; points beyond sit on the top edge and the note says so.
    const zecha = lsStudy === 'zecha';
    const cap = zecha && !useLog ? Math.ceil(series[0].pts[Math.floor(series[0].pts.length * 0.99)].hl / 50) * 50 : Infinity;
    const y1 = useLog ? Math.log10(hi * 1.1) : cap !== Infinity ? cap : Math.ceil(hi / 5) * 5;
    const y = v => mg.t + ph - ((useLog ? Math.log10(Math.max(v, 0.1)) : Math.min(v, cap)) - y0) / (y1 - y0) * ph;
    const x = pc => mg.l + (pc / 100) * pw;

    const svg = svgEl('svg', {
      width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: 'img',
      'aria-label': `Half-life against rank for ${series.map(s => `${nf(s.pts.length)} proteins in ${s.label}`).join('; ')}. The table below lists the same values.`,
    }, box);

    const ticks = useLog
      ? (zecha ? [0.25, 1, 4, 16, 64, 256, 1024, 4096] : [0.25, 0.5, 1, 2, 4, 8, 16, 32]).filter(v => v >= Math.pow(10, y0) && v <= Math.pow(10, y1))
      : Array.from({ length: 6 }, (_, i) => (y1 / 5) * i);
    for (const v of ticks) {
      svgEl('line', { x1: mg.l, x2: W - mg.r, y1: y(v), y2: y(v), class: v === 0 ? 'ax' : 'gr' }, svg);
      const t = svgEl('text', { x: mg.l - 8, y: y(v) + 4, 'text-anchor': 'end' }, svg);
      t.textContent = nf(v);
    }
    for (let pc = 0; pc <= 100; pc += 25) {
      const t = svgEl('text', { x: x(pc), y: H - mg.b + 18, 'text-anchor': 'middle' }, svg);
      t.textContent = pc + '%';
    }
    const xt = svgEl('text', { x: mg.l + pw / 2, y: H - 6, 'text-anchor': 'middle' }, svg);
    xt.textContent = 'Proteins ordered by half-life (shortest to longest)';
    const yt = svgEl('text', { x: 0, y: 0, 'text-anchor': 'middle', transform: `translate(13 ${mg.t + ph / 2}) rotate(-90)` }, svg);
    yt.textContent = 'Half-life (hours)' + (useLog ? ', log scale' : '');

    const refAt = zecha ? Z_END : CUTOFF;
    if (refAt <= Math.pow(10, y1) || !useLog) {
      svgEl('line', { x1: mg.l, x2: W - mg.r, y1: y(refAt), y2: y(refAt), class: 'ref' }, svg);
      // Zecha's curve crosses 48 h towards the right, so its label goes on the empty left.
      const rl = svgEl('text', { x: zecha ? mg.l + 6 : W - mg.r, y: y(refAt) - 6, 'text-anchor': zecha ? 'start' : 'end' }, svg);
      rl.textContent = zecha ? '48 h: end of the experiment' : '8 h: the study’s short-lived cutoff';
    }

    // Curves. Thinned to at most one point per horizontal pixel: the shape is identical and
    // a path with 1,900 nodes per cell line is wasteful.
    for (const s of series) {
      const n = s.pts.length, step = Math.max(1, Math.floor(n / Math.max(1, Math.round(pw))));
      let d = '';
      for (let k = 0; k < n; k += step) d += `${d ? 'L' : 'M'}${x((k / (n - 1)) * 100).toFixed(1)},${y(s.pts[k].hl).toFixed(1)}`;
      d += `L${x(100).toFixed(1)},${y(s.pts[n - 1].hl).toFixed(1)}`;
      svgEl('path', {
        d, fill: 'none', 'stroke-width': 2.5, 'stroke-linejoin': 'round', 'stroke-linecap': 'round',
        stroke: s.name ? `var(--c-${s.name})` : 'var(--mark-short)',
      }, svg);
    }

    // Gene-ontology members, drawn under the red search markers. Many points at once, so these
    // are small and translucent: the shape of where the set sits on the curve is the signal.
    const goVals = [], marks = [];
    if (goSet) {
      const rugY = H - mg.b;
      for (const s of series) {
        const n = s.pts.length;
        s.pts.forEach((p, k) => {
          if (!goSet.has(p.base)) return;
          goVals.push(p.hl);
          const px = x(n === 1 ? 50 : (k / (n - 1)) * 100);
          // A tick on the axis as well as a dot on the curve: where a set sits along the
          // ranking is the thing worth seeing, and ticks read even where the curves crowd.
          svgEl('line', { x1: px, x2: px, y1: rugY, y2: rugY + 7, class: 'gorug' }, svg);
          svgEl('circle', { cx: px, cy: y(p.hl), r: 3.5, class: 'godot' }, svg);
          marks.push({ px, py: y(p.hl), p, s, rank: k + 1, total: n });
        });
      }
    }

    // Red markers for searched or selected proteins. Every hit gets a dot; labels are one per
    // protein (not per cell line) and are pushed apart vertically, or dropped if there are many.
    for (const ht of hits) {
      svgEl('line', { x1: x(ht.pctX), x2: x(ht.pctX), y1: y(ht.p.hl), y2: H - mg.b, class: 'hitline' }, svg);
      svgEl('circle', { cx: x(ht.pctX), cy: y(ht.p.hl), r: 5, class: 'hitdot' }, svg);
      marks.push({ px: x(ht.pctX), py: y(ht.p.hl), p: ht.p, s: ht.s, rank: ht.rank, total: ht.total });
    }
    const perProtein = new Map();
    for (const ht of hits) if (!perProtein.has(ht.p.acc)) perProtein.set(ht.p.acc, ht);
    if (perProtein.size <= 10) {
      const labels = [...perProtein.values()]
        .map(ht => ({ ht, px: x(ht.pctX), py: y(ht.p.hl) - 9, text: ht.p.gene || ht.p.acc }))
        .sort((a, b) => a.py - b.py);
      // Greedy placement: a label only moves when it would collide with one already placed,
      // which means sharing roughly the same x as well as the same y. Try up, then down.
      const GAP = 13, NEAR = 8 + 7.2 * Math.max(...labels.map(L => L.text.length));
      const placed = [];
      const clash = (px, py) => placed.some(o => Math.abs(o.px - px) < NEAR && Math.abs(o.py - py) < GAP);
      for (const L of labels) {
        if (clash(L.px, L.py)) {
          let moved = false;
          for (let d = GAP; d <= GAP * 6 && !moved; d += GAP) {
            for (const cand of [L.py - d, L.py + d]) {
              if (cand > mg.t + 8 && cand < H - mg.b - 4 && !clash(L.px, cand)) { L.py = cand; moved = true; break; }
            }
          }
          if (!moved) { L.skip = true; continue; }
        }
        placed.push(L);
      }
      for (const L of placed) {
        const toLeft = L.px > mg.l + pw * 0.7;
        const t = svgEl('text', {
          x: L.px + (toLeft ? -9 : 9), y: L.py, 'text-anchor': toLeft ? 'end' : 'start', class: 'hitlab',
        }, svg);
        t.textContent = L.text;
      }
    }

    // Hover readout for every marked point: which protein, which cell line, where it sits.
    // Only marked points respond; hit-testing 1,900 unmarked points would be noise.
    if (marks.length) {
      const tip = h('div', 'tip'); tip.hidden = true; box.append(tip);
      const halo = svgEl('circle', { r: 8, class: 'markhalo', visibility: 'hidden' }, svg);
      const area = svgEl('rect', { x: mg.l - 12, y: mg.t, width: pw + 24, height: ph + 12, fill: 'transparent' }, svg);
      const hide = () => { tip.hidden = true; halo.setAttribute('visibility', 'hidden'); };
      const show = m => {
        halo.setAttribute('cx', m.px); halo.setAttribute('cy', m.py);
        halo.setAttribute('visibility', 'visible');
        tip.replaceChildren();
        tip.append(h('div', 't', m.p.gene || m.p.acc));
        const line = h('div', 'r');
        if (m.s.name) {
          line.style.setProperty('--c', `var(--c-${m.s.name})`);
          line.append(h('i'), h('b', '', fmtHl(m.p.hl) + ' h'), h('span', '', m.s.name));
        } else {
          line.append(h('b', '', fmtHl(m.p.hl) + ' h'), h('span', '', `median of ${m.p.n} cell ${m.p.n === 1 ? 'line' : 'lines'}`));
        }
        tip.append(line);
        tip.append(h('div', 'sub', `${m.p.acc} · shorter-lived than ${Math.round(100 - (m.rank / m.total) * 100)}% of ${m.s.name || 'plotted'} proteins`));
        tip.hidden = false;
        const w = tip.offsetWidth || 200, ht_ = tip.offsetHeight || 60;
        tip.style.left = Math.max(0, Math.min(m.px + 14, W - w)) + 'px';
        tip.style.top = Math.max(0, m.py - ht_ - 12) + 'px';
      };
      const nearest = e => {
        const b = svg.getBoundingClientRect();
        const mx = e.clientX - b.left, my = e.clientY - b.top;
        let best = null, bd = 15 * 15;
        for (const m of marks) {
          const dx = m.px - mx, dy = m.py - my, d = dx * dx + dy * dy;
          if (d < bd) { bd = d; best = m; }
        }
        return best;
      };
      let under = null;
      area.addEventListener('pointermove', e => {
        under = nearest(e);
        area.style.cursor = under ? 'pointer' : 'default';
        if (under) show(under); else hide();
      });
      area.addEventListener('pointerleave', () => { under = null; hide(); });
      // Clicking a marked point searches for it, which filters the table and swaps the decay
      // curves below to that protein. The search box is the single place "which protein" lives,
      // so the click writes there rather than keeping a second kind of selection.
      area.addEventListener('click', e => {
        const m = nearest(e) || under;
        if (!m) return;
        pickProtein(m.p.gene || m.p.acc, m.p.acc);
      });
    }

    // Legend
    for (const s of series) {
      const sp = h('span');
      if (s.name) sp.style.setProperty('--c', `var(--c-${s.name})`);
      else sp.style.setProperty('--c', 'var(--mark-short)');
      sp.append(h('i'), document.createTextNode(`${s.label} (${nf(s.pts.length)} proteins)`));
      legend.append(sp);
    }
    if (goSet) {
      const sp = h('span');
      sp.append(h('i', 'go'), document.createTextNode(goLabel));
      legend.append(sp);
    }
    if (hits.length) {
      const sp = h('span');
      sp.append(h('i', 'hit'), document.createTextNode(tokens.length ? 'your search' : 'selected protein'));
      legend.append(sp);
    }

    // Readout under the chart. The GO sentence comes first: it is a statement about the data,
    // where the search sentence is only about where the viewer's proteins sit.
    if (goSet) {
      const all = series.flatMap(s => s.pts.map(p => p.hl));
      const gp = h('span', 'go-note');
      if (goVals.length) {
        const mg_ = median(goVals), ma = median(all);
        const dir = mg_ < ma ? 'shorter' : mg_ > ma ? 'longer' : 'the same';
        gp.append(
          h('b', '', goLabel), document.createTextNode(`: ${nf(goVals.length)} of the plotted points, median half-life `),
          h('b', '', fmtHl(mg_) + ' h'), document.createTextNode(dir === 'the same' ? ', the same as all plotted proteins. ' : `, ${dir}-lived than all plotted proteins at `),
          dir === 'the same' ? document.createTextNode('') : h('b', '', fmtHl(ma) + ' h'),
          document.createTextNode('. '),
        );
      } else {
        gp.append(h('b', '', goLabel), document.createTextNode(': none of its proteins have a fitted half-life in the selected cell lines. '));
      }
      note.append(gp);
    }
    if (tokens.length && !hits.length) {
      note.append(document.createTextNode('No protein matching that search has a fitted half-life in the selected cell lines.'));
    } else if (hits.length && perProtein.size <= 10) {
      const byAccHits = new Map();
      for (const ht of hits) {
        const k = ht.p.acc;
        if (!byAccHits.has(k)) byAccHits.set(k, []);
        byAccHits.get(k).push(ht);
      }
      const parts = [];
      for (const [acc, list] of byAccHits) {
        const g = list[0].p.gene || acc;
        const bits = list.map(ht => `${ht.s.name ? ht.s.name + ' ' : ''}${fmtHl(ht.p.hl)} h, shorter-lived than ${Math.round(100 - (ht.rank / ht.total) * 100)}% of proteins`);
        parts.push(`${g}: ${bits.join('; ')}`);
      }
      note.append(h('b', '', parts.length === 1 ? '' : nf(parts.length) + ' proteins marked. '), document.createTextNode(parts.join(' · ')));
      const missed = tokens.filter(t => !hits.some(ht => matches(ht.p.r, t)));
      if (missed.length) {
        note.append(document.createTextNode(` · No fitted half-life in the selected cell lines for ${missed.join(', ').toUpperCase()}, so nothing is marked for it.`));
      }
    } else if (hits.length) {
      note.append(h('b', '', nf(hits.length)), document.createTextNode(' points marked in red. Narrow the search to see labels.'));
    } else {
      note.append(document.createTextNode('Search for a gene or UniProt ID above to mark it in red, or click a row in the table.'));
    }
    if (zecha) {
      if (note.textContent && !/[.] ?$/.test(note.textContent)) note.append(document.createTextNode('.'));
      const inf = ROWS.filter(r => r.cells[HELA] && r.cells[HELA].hl === Infinity && !(f.noIso && r.iso));
      const over = series[0].pts.filter(p => p.hl > cap).length;
      const mine = tokens.length ? inf.filter(r => tokens.some(t => matches(r, t))) : [];
      if (mine.length && mine.length <= 10) note.append(document.createTextNode(` ${mine.map(r => r.gene || r.acc).join(', ')}: published as infinite, so not on the curve.`));
      note.append(document.createTextNode(` ${nf(inf.length)} proteins with a half-life published as infinite are not drawn.`
        + (over ? ` ${nf(over)} above ${nf(cap)} h sit on the top edge; the log axis shows them in place.` : '')));
    }
  }

  // ---------- detail panel ----------
  function stat(vals, t) {
    const xs = [];
    for (let k = 0; k < 16; k++) if (TP[k] === t && vals[k] !== null) xs.push(vals[k]);
    if (!xs.length) return null;
    return { mean: xs.reduce((a, b) => a + b, 0) / xs.length, min: Math.min(...xs), max: Math.max(...xs), n: xs.length };
  }
  function reading(m) {
    if (!m) return { val: 'not detected', txt: 'This protein entry was not quantified in this cell line.' };
    const left = m.rem8 === null ? '' : `${pct(m.rem8)} of the starting signal remained at 8 h`;
    if (m.hl !== null && m.sl) return { val: fmtHl(m.hl) + ' h', txt: `Short-lived. ${left}.` };
    if (m.hl !== null) return { val: fmtHl(m.hl) + ' h', txt: `Half-life above 8 h, extrapolated beyond the measured window. ${left}.` };
    if (m.rem8 !== null && m.rem8 >= 0.85) return { val: 'none fitted', txt: `Detected, with little change: ${left}, so no half-life was reported. Under cycloheximide it is stable or declines slowly.` };
    return { val: 'none fitted', txt: `Detected and the signal fell (${left}), but the entry did not meet the study’s reporting criteria: a curve fit with R² above 0.8, or it was excluded as an extracellular matrix protein. This does not show the protein is long-lived.` };
  }
  function choose(acc, userAction) {
    selected = acc;
    for (const tr of $('#grid').querySelectorAll('tbody tr')) tr.setAttribute('aria-selected', String(tr.dataset.acc === acc));
    renderDetail();
    if (!tokens.length) renderLandscape(); // with no search, the curve marks the selected protein
    if (userAction && window.matchMedia('(max-width: 1080px)').matches) $('#detail').scrollIntoView({ block: 'start', behavior: 'smooth' });
  }
  // What the protein is, from UniProt. Isoform accessions carry no entry of their own, so the
  // lookup is by base accession, which is also what the UniProt link points at.
  function renderFunc(r) {
    const box = $('#d-func');
    box.replaceChildren();
    if (!shardReady('fn', r.base)) {
      box.hidden = false;
      box.append(h('p', 'fn-wait', 'Looking up what this protein does…'));
      return;
    }
    const ent = fn.get(r.base);
    box.hidden = !ent;
    if (!ent) return;
    const [name, blurb] = ent;
    if (name) box.append(h('div', 'fn-name', name));
    if (blurb) box.append(h('p', '', blurb));
    box.append(h('p', 'fn-src', 'Description from UniProt'));
  }

  // The panel shows one study at a time, so it stays the same length however many are added. Each
  // button carries that study's own values, which keeps the comparison in view. To add a study:
  // an entry here, a #d-study-<id> section in index.html, and its shard kind in loadShard.
  const STUDIES = [
    { id: 'li', name: 'Li 2021', kind: 'tc', has: hasLi, draw: () => renderCurves(), summary: r => {
      const hs = r.cells.slice(0, N_LI).filter(m => m && m.hl !== null).map(m => m.hl);
      if (!hs.length) return 'none fitted';
      const lo = fmtHl(Math.min(...hs)), hi = fmtHl(Math.max(...hs));
      return (lo === hi ? lo : `${lo}–${hi}`) + ' h';
    } },
    { id: 'zecha', name: 'Zecha 2018', kind: 'tcz', has: r => !!r.cells[HELA], draw: () => renderZecha(),
      summary: r => (r.cells[HELA].hl === Infinity ? '∞' : fmtHl(r.cells[HELA].hl) + ' h') },
  ];
  // The viewer's choice carries over from protein to protein. Where the protein is missing from
  // that study, another one is shown without forgetting the choice.
  let dStudy = 'li';
  const activeStudy = r => STUDIES.find(s => s.id === dStudy && s.has(r)) || STUDIES.find(s => s.has(r));

  function renderStudySwitch(r) {
    const box = $('#d-studies'), cur = activeStudy(r);
    box.replaceChildren();
    for (const s of STUDIES) {
      const has = s.has(r), lab = h('label'), inp = h('input'), body = h('span');
      inp.type = 'radio'; inp.name = 'dstudy'; inp.value = s.id; inp.checked = s === cur; inp.disabled = !has;
      body.append(h('b', '', s.name), h('small', '', has ? s.summary(r) : 'not quantified'));
      inp.addEventListener('change', () => { dStudy = s.id; showStudy(r); });
      lab.append(inp, body); box.append(lab);
    }
  }
  function showStudy(r) {
    const cur = activeStudy(r), token = detailToken;
    for (const s of STUDIES) $('#d-study-' + s.id).hidden = s !== cur;
    // Only the study on screen is fetched. A late arrival is dropped if either has changed.
    if (!shardReady(cur.kind, r.base)) {
      loadShard(cur.kind, r.base).then(() => { if (token === detailToken && activeStudy(r) === cur) cur.draw(); });
    }
    cur.draw();
  }

  let detailToken = 0;
  function renderDetail() {
    const r = byAcc.get(selected);
    if (!r) return;
    // Pull in this protein's shards, then redraw only the parts that were waiting on them.
    // The token drops a late arrival whose protein is no longer the selected one.
    const token = ++detailToken;
    if (!shardReady('fn', r.base)) {
      loadShard('fn', r.base).then(() => { if (token === detailToken) renderFunc(r); });
    }
    $('#d-gene').replaceChildren(document.createTextNode(r.gene || 'Unnamed protein'));
    if (r.iso) { const t = h('span', 'iso', 'isoform ' + r.acc.split('-')[1]); $('#d-gene').append(t); }
    const sub = $('#d-sub'); sub.replaceChildren();
    const a = h('a', 'mono', r.acc); a.href = 'https://www.uniprot.org/uniprotkb/' + r.base + '/entry';
    const nDet = r.cells.filter(Boolean).length;
    sub.append(document.createTextNode('UniProt '), a, document.createTextNode(` · detected in ${nDet} of ${LINES.length} cell lines`));
    renderFunc(r);

    const sib = $('#d-sib'); sib.replaceChildren();
    const others = (byBase.get(r.base) || []).filter(x => x !== r.acc);
    sib.hidden = !others.length;
    if (others.length) {
      sib.append(document.createTextNode('Same protein, other entries in the data:'));
      others.forEach(x => { const b = h('button', '', x); b.type = 'button'; b.addEventListener('click', () => choose(x, false)); sib.append(b); });
    }
    const lg = $('#d-legend'); lg.replaceChildren();
    $('#d-compare').hidden = STUDIES.filter(s => s.has(r)).length < 2;
    renderStudySwitch(r);
    LI_LINES.forEach((n, i) => { if (!r.cells[i]) return; const s = h('span'); s.style.setProperty('--c', `var(--c-${n})`); s.append(h('i'), document.createTextNode(n)); lg.append(s); });

    const ul = $('#d-readings'); ul.replaceChildren();
    LI_LINES.forEach((n, i) => {
      const m = r.cells[i], rd = reading(m);
      const li = h('li'), nm = h('span', 'nm'); const sw = h('span', 'swatch'); sw.style.setProperty('--c', `var(--c-${n})`);
      nm.append(sw, document.createTextNode(n));
      li.append(nm, h('span', 'val', rd.val), h('span', 'txt', rd.txt));
      const pep = k => `${k} ${k === 1 ? 'peptide' : 'peptides'}`;
      if (m && m.hl !== null) li.append(h('span', 'meta', `Fit: ${m.model || 'n/a'} · R² ${m.r2.toFixed(2)} · ${pep(m.npep)}`));
      else if (m) li.append(h('span', 'meta', `${pep(m.npep)} quantified`));
      ul.append(li);
    });
    showStudy(r);
  }
  function curvesWaiting(box, kind, base) {
    const state = shardState.get(kind + ':' + shardOf(base));
    if (state === true) return false;
    box.append(h('p', 'muted', state === 'failed'
      ? 'The curves could not be loaded. Reload the page to try again.'
      : 'Loading curves…'));
    return true;
  }
  function renderCurves() {
    const box = $('#curves'), vals = $('#d-vals');
    box.replaceChildren(); vals.replaceChildren();
    const r = byAcc.get(selected);
    if (!hasLi(r) || curvesWaiting(box, 'tc', r.base)) return;
    const series = [];
    LI_LINES.forEach((n, i) => {
      const m = r.cells[i], v = m && tc.get(m.id);
      if (v) series.push({ n, color: `var(--c-${n})`, pts: TIMES.map(t => stat(v, t)) });
    });
    drawChart(box, vals, series, {
      times: TIMES, ticks: TIMES, xLabel: 'Hours in cycloheximide', yLabel: 'Signal left (% of 0 h)', half: '50%: one half-life', first: 'Cell line',
      aria: 'Decay curves: signal remaining over 8 hours of cycloheximide.',
    });
  }

  // Zecha 2018: one reading and two label curves. The curves show label replacement, which includes
  // dilution by cell division; the published half-life has that taken out, so it is always longer
  // than where the curves cross 50%. The wording here has to keep the two apart.
  function zReading(m) {
    const t50 = `Half the label was replaced in ${fmtHl(m.t50)} h`;
    if (m.hl === Infinity) return { val: '∞', txt: `Published as infinite. ${t50}, no faster than the cells were dividing, so no degradation could be measured.` };
    return { val: fmtHl(m.hl) + ' h', txt: `Half-life after allowing for cell division. ${t50}.${m.hl > Z_END ? ' This is longer than the 48 h experiment, so it is less certain.' : ''}` };
  }
  function renderZecha() {
    const r = byAcc.get(selected), m = r.cells[HELA];
    const box = $('#curvesz'), vals = $('#d-valsz'), ul = $('#d-readingsz');
    box.replaceChildren(); vals.replaceChildren(); ul.replaceChildren();
    if (!m) return;
    const rd = zReading(m), li = h('li'), nm = h('span', 'nm'), sw = h('span', 'swatch');
    sw.style.setProperty('--c', 'var(--c-HeLa)');
    nm.append(sw, document.createTextNode('HeLa'));
    li.append(nm, h('span', 'val', rd.val), h('span', 'txt', rd.txt));
    const count = (k, one, many) => `${k} ${k === 1 ? one : many}`;
    li.append(h('span', 'meta', `${count(m.ncurve, 'curve', 'curves')} from ${count(m.nrep, 'culture', 'cultures')} · ${count(m.npep, 'unique peptide', 'unique peptides')}`));
    if (m.npep <= 2 || m.ncurve <= 2) li.append(h('span', 'txt', 'Few measurements stand behind this value, so treat it with care.'));
    if (m.contam) li.append(h('span', 'txt', 'The authors mark this protein as a common laboratory contaminant.'));
    ul.append(li);
    if (curvesWaiting(box, 'tcz', r.base)) return;
    const rec = tcz.get(m.id);
    if (rec) {
      const [group, loss, gain] = rec, members = group.split(';');
      if (m.mixed) li.append(h('span', 'txt', `Measured for a group that contains more than one protein (${members.join(', ')}), so the value may not belong to this one alone.`));
      else if (members.length > 1) li.append(h('span', 'meta', `Reported for the group ${members.join(', ')}`));
      const across = reps => Z_TIMES.map((t, k) => {
        const xs = reps.map(v => v[k]);
        return { mean: xs.reduce((a, b) => a + b, 0) / xs.length, min: Math.min(...xs), max: Math.max(...xs), n: xs.length };
      });
      const series = [];
      if (loss.length) series.push({ n: 'Old label left', color: 'var(--c-HeLa)', pts: across(loss) });
      if (gain.length) series.push({ n: 'New label taken up', color: 'var(--c-HeLa)', dash: true, pts: across(gain) });
      drawChart(box, vals, series, {
        times: Z_TIMES, ticks: [0, 6, 16, 24, 34, 48], xLabel: 'Hours after the label switch', yLabel: 'Share of label (%)', half: '50%: half the label replaced', first: 'Curve',
        aria: 'Label curves in HeLa: old label lost and new label gained over 48 hours.',
      });
    }
  }

  // Shared by both studies. cfg.times are the measured points; cfg.ticks the ones labelled.
  function drawChart(box, vals, series, cfg) {
    if (!series.length) { box.append(h('p', 'muted', 'No time-course data for this entry.')); return; }
    const TIMES = cfg.times, tEnd = TIMES[TIMES.length - 1];

    const W = Math.max(260, box.clientWidth), H = 252, mg = { l: 54, r: 14, t: 10, b: 40 };
    let ymax = 0;
    series.forEach(s => s.pts.forEach(p => { if (p) ymax = Math.max(ymax, p.max); }));
    ymax = Math.max(1.1, Math.ceil(ymax * 4) / 4);
    const x = t => mg.l + (t / tEnd) * (W - mg.l - mg.r);
    const y = v => mg.t + (1 - v / ymax) * (H - mg.t - mg.b);
    const svg = svgEl('svg', { width: W, height: H, viewBox: `0 0 ${W} ${H}`, tabindex: 0, role: 'img', 'aria-label': cfg.aria + ' Use left and right arrow keys to read each time point. A table of values follows.' }, box);
    for (let v = 0; v <= ymax + 1e-9; v += 0.25) {
      svgEl('line', { x1: mg.l, x2: W - mg.r, y1: y(v), y2: y(v), class: v === 0 ? 'ax' : 'gr' }, svg);
      const t = svgEl('text', { x: mg.l - 8, y: y(v) + 4, 'text-anchor': 'end' }, svg); t.textContent = Math.round(v * 100) + '%';
    }
    cfg.ticks.forEach(t => { const tx = svgEl('text', { x: x(t), y: H - mg.b + 16, 'text-anchor': 'middle' }, svg); tx.textContent = t; });
    const xt = svgEl('text', { x: mg.l + (W - mg.l - mg.r) / 2, y: H - 6, 'text-anchor': 'middle' }, svg); xt.textContent = cfg.xLabel;
    const yt = svgEl('text', { x: 0, y: 0, 'text-anchor': 'middle', transform: `translate(11 ${mg.t + (H - mg.t - mg.b) / 2}) rotate(-90)` }, svg); yt.textContent = cfg.yLabel;
    svgEl('line', { x1: x(0), x2: x(tEnd), y1: y(0.5), y2: y(0.5), class: 'ref' }, svg);
    const rl = svgEl('text', { x: W - mg.r, y: y(0.5) - 5, 'text-anchor': 'end' }, svg); rl.textContent = cfg.half;

    for (const s of series) {
      const g = svgEl('g', { style: `--c: ${s.color}` }, svg);
      s.pts.forEach((p, k) => { if (p) svgEl('line', { x1: x(TIMES[k]), x2: x(TIMES[k]), y1: y(p.min), y2: y(p.max), stroke: 'var(--c)', 'stroke-width': 1.5, opacity: 0.55 }, g); });
      const d = s.pts.map((p, k) => p ? `${k ? 'L' : 'M'}${x(TIMES[k])},${y(p.mean)}` : '').join('');
      svgEl('path', { d, fill: 'none', stroke: 'var(--c)', 'stroke-width': 2, 'stroke-linejoin': 'round', 'stroke-linecap': 'round', ...(s.dash ? { 'stroke-dasharray': '5 5' } : {}) }, g);
      s.pts.forEach((p, k) => { if (p) svgEl('circle', { cx: x(TIMES[k]), cy: y(p.mean), r: s.dash ? 3.5 : 4, fill: s.dash ? 'var(--surface)' : 'var(--c)', stroke: s.dash ? 'var(--c)' : 'var(--surface)', 'stroke-width': 2 }, g); });
    }
    const cross = svgEl('line', { y1: mg.t, y2: H - mg.b, class: 'cross', visibility: 'hidden' }, svg);
    const hit = svgEl('rect', { x: mg.l - 10, y: mg.t, width: W - mg.l - mg.r + 20, height: H - mg.t - mg.b, fill: 'transparent' }, svg);
    const tip = h('div', 'tip'); tip.hidden = true; box.append(tip);
    let cur = TIMES.length - 1;
    const show = k => {
      cur = k;
      const xx = x(TIMES[k]);
      cross.setAttribute('x1', xx); cross.setAttribute('x2', xx); cross.setAttribute('visibility', 'visible');
      tip.replaceChildren(h('div', 't', TIMES[k] + ' h'));
      for (const s of series) {
        const p = s.pts[k]; if (!p) continue;
        const row = h('div', 'r'); row.style.setProperty('--c', s.color); if (s.dash) row.classList.add('dash');
        row.append(h('i'), h('b', '', pct(p.mean)), h('span', '', `${s.n} (${p.n} ${p.n === 1 ? 'replicate' : 'replicates'})`));
        tip.append(row);
      }
      tip.hidden = false;
      const w = tip.offsetWidth || 190;
      tip.style.left = (xx + 14 + w > W ? Math.max(0, xx - 14 - w) : xx + 14) + 'px';
      tip.style.top = '8px';
    };
    const hide = () => { cross.setAttribute('visibility', 'hidden'); tip.hidden = true; };
    const nearest = px => { let best = 0, bd = Infinity; TIMES.forEach((t, k) => { const dd = Math.abs(x(t) - px); if (dd < bd) { bd = dd; best = k; } }); return best; };
    hit.addEventListener('pointermove', e => show(nearest(e.clientX - svg.getBoundingClientRect().left)));
    hit.addEventListener('pointerleave', hide);
    svg.addEventListener('focus', () => show(cur));
    svg.addEventListener('blur', hide);
    svg.addEventListener('keydown', e => {
      if (e.key === 'ArrowRight') { e.preventDefault(); show(Math.min(TIMES.length - 1, cur + 1)); }
      if (e.key === 'ArrowLeft') { e.preventDefault(); show(Math.max(0, cur - 1)); }
      if (e.key === 'Escape') hide();
    });

    const tbl = h('table'), hd = h('tr');
    hd.append(h('th', '', cfg.first));
    TIMES.forEach(t => hd.append(h('th', '', t + ' h')));
    tbl.append(h('thead')); tbl.firstChild.append(hd);
    const tb = h('tbody');
    for (const s of series) {
      const tr = h('tr'); tr.append(h('td', '', s.n));
      s.pts.forEach(p => tr.append(h('td', '', p ? pct(p.mean) : '')));
      tb.append(tr);
    }
    tbl.append(tb); vals.append(tbl);
  }

  // ---------- controls ----------
  const debounce = (fn, ms) => { let t; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; };
  function update(resetPage = true) {
    if (resetPage) page = 0;
    compute(); renderGrid(); renderPager(); renderLandscape();
  }
  function defaultSort() { sort = f.mode === 'wide' ? { key: 'minhl', dir: 1 } : { key: 'hl', dir: 1 }; }
  function syncControls() {
    $('#q').value = f.q;
    document.querySelectorAll('input[name="mode"]').forEach(r => { r.checked = r.value === f.mode; });
    $('#noiso').checked = f.noIso;
  }

  function init() {
    // header figures come from the data, not typed in
    const all = ROWS.flatMap(r => r.cells.filter(Boolean));
    $('#st-acc').textContent = nf(ROWS.length);
    $('#st-hl').textContent = nf(all.filter(m => Number.isFinite(m.hl)).length);
    $('#st-short').textContent = nf(ROWS.filter(r => r.nsl > 0).length);

    syncControls();
    fillModeSelect();
    $('#q').addEventListener('input', debounce(e => {
      f.q = e.target.value; tokens = f.q.toLowerCase().split(/[\s,;]+/).filter(Boolean); update();
    }, 150));
    document.querySelectorAll('input[name="mode"]').forEach(r => r.addEventListener('change', () => {
      f.mode = r.value; defaultSort(); syncControls(); update();
    }));
    $('#noiso').addEventListener('change', e => { f.noIso = e.target.checked; update(); });
    $('#goterm').addEventListener('change', e => { setGoTerm(e.target.value); update(); });
    $('#lsstudy').addEventListener('change', e => { lsStudy = e.target.value; fillModeSelect(); renderLandscape(); });
    $('#lsmode').addEventListener('change', e => { lsMode = e.target.value; renderLandscape(); });
    document.querySelectorAll('input[name="lsscale"]').forEach(r => r.addEventListener('change', () => {
      if (r.checked) { lsScale = r.value; renderLandscape(); }
    }));
    $('#reset').addEventListener('click', () => {
      f = defaults(); tokens = []; defaultSort(); setGoTerm('');
      if (goData) $('#goterm').value = '';
      syncControls(); fillModeSelect(); update(); $('#copystatus').textContent = '';
    });
    $('#copy').addEventListener('click', copyTable);

    if (!byAcc.has(selected)) selected = ROWS[0].acc;
    defaultSort();
    update();
    renderDetail();

    let lastLsW = 0;
    new ResizeObserver(debounce(() => {
      const lw = $('#landscape').clientWidth;
      if (lw !== lastLsW) { lastLsW = lw; renderLandscape(); }
      const r = byAcc.get(selected), cur = activeStudy(r);
      const box = $(`#d-study-${cur.id} .curves`), svg = $('svg', box);
      if (box.clientWidth && shardReady(cur.kind, r.base) && (!svg || Math.abs(svg.getAttribute('width') - box.clientWidth) > 2)) cur.draw();
    }, 120)).observe(document.body);
  }

  async function copyTable() {
    const out = [];
    const num = v => (v === null ? '' : v === Infinity ? 'inf' : String(v));
    const colName = n => (n === 'HeLa' ? 'HeLa_zecha2018' : n) + '_half_life_h';
    if (f.mode === 'wide') {
      const ls = LINES.filter((n, i) => f.lines[i]);
      out.push(['gene', 'uniprot', ...ls.map(colName), 'short_lived_in_n_li2021_lines'].join('\t'));
      for (const r of view) {
        out.push([r.gene, r.acc, ...LINES.map((n, i) => f.lines[i] ? (r.cells[i] ? (r.cells[i].hl === null ? 'no_half_life' : num(r.cells[i].hl)) : '') : null).filter(v => v !== null), hasLi(r) ? r.nsl : ''].join('\t'));
      }
    } else {
      out.push(['gene', 'uniprot', 'study', 'cell_line', 'half_life_h', 'signal_left_at_8h', 'r_squared', 'fit', 'peptides', 'short_lived'].join('\t'));
      for (const m of view) out.push([m.gene, m.acc, studyOf(m.line), LINES[m.line], num(m.hl), num(m.rem8), num(m.r2), m.model, num(m.npep), m.line === HELA ? '' : m.sl ? 1 : 0].join('\t'));
    }
    const text = out.join('\n'), st = $('#copystatus');
    try {
      await navigator.clipboard.writeText(text);
      st.textContent = `Copied ${nf(view.length)} rows as tab-separated text.`;
    } catch (e) {
      try {
        const ta = h('textarea'); ta.value = text; ta.style.position = 'fixed'; ta.style.opacity = '0'; document.body.append(ta); ta.select();
        const ok = document.execCommand('copy'); ta.remove();
        st.textContent = ok ? `Copied ${nf(view.length)} rows as tab-separated text.` : 'This browser blocked copying. Select the table rows and copy them manually.';
      } catch (e2) { st.textContent = 'This browser blocked copying. Select the table rows and copy them manually.'; }
    }
  }

  load();
})();
