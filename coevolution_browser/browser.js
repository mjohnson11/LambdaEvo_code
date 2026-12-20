// ============================================================================
// Lambda Coevolution Browser (D3 v7 + HTML5 Canvas)
// ============================================================================

const DPR = window.devicePixelRatio || 1;

// Loaded data
let focalLines = [];
let extraLines = [];
let extraLoaded = false;
let showExtra = false;
let visibleLines = [];

const barcodeColors = { host: {}, phage: {} };
let associations = [];
const mutToAssocs = new Map();     // mutId -> [assoc]
const lineMutToAssocs = new Map(); // `${line}||${mutId}` -> [assoc]
const bcToAssocs = new Map();      // `${kind}||${bc}` -> [assoc]
const lineBcToAssocs = new Map();  // `${line}||${kind}||${bc}` -> [assoc]

// Interaction state
let activeTab = 'browser';  // 'browser' | 'about'
let hoveredBarcode = null;  // { bc, kind: 'host' | 'phage', sourceLine }
let selectedBarcode = null; // { bc, kind: 'host' | 'phage' }
let hoveredMut = null;      // { mutId, kind: 'host' | 'phage', sourceLine }
let selectedMut = null;     // { mutId, kind: 'host' | 'phage', sourceLine, row }

// Collapsible rows (Phage Muller in Pellet* hidden by default)
const collapsedRows = new Set(['phagePelletMuller']);

// WGS Filter state (ALL genes shown by default)
let wgsGeneChip = '';           // exact gene_name token match when non-empty
let wgsSearchQuery = '';        // broad substring match when non-empty
const activeHostContigs = new Set(['NZ_CP053604_Tn7BC', 'LbCas12LOM']);
const activeWgsCategories = new Set(); // empty = all shown
let assocOnlyFilter = false;

const WGS_LEGEND_GROUPS = [
  { key: 'SNP_syn', label: 'SNP syn',       color: '#3498db', match: r => r.type === 'SNP' && r.mutation_category === 'snp_synonymous' },
  { key: 'SNP_non', label: 'SNP nonsyn',    color: '#e74c3c', match: r => r.type === 'SNP' && r.mutation_category !== 'snp_synonymous' },
  { key: 'DEL',     label: 'DEL',           color: '#e67e22', match: r => r.type === 'DEL' },
  { key: 'INS',     label: 'INS',           color: '#27ae60', match: r => r.type === 'INS' },
  { key: 'MOB',     label: 'MOB (IS)',      color: '#1abc9c', match: r => r.type === 'MOB' },
  { key: 'SUB',     label: 'SUB',           color: '#9b59b6', match: r => r.type === 'SUB' },
  { key: 'homol',   label: 'Homologous',    color: '#333333', match: r => r.in_homologous_segment === 'True' },
];
const WGS_DEFAULT_COLOR = '#95a5a6';

const LOGIT_MIN = 1e-4;
const LOGIT_MAX = 0.99;
const LOGIT_TICKS = [1e-4, 1e-3, 0.01, 0.1, 0.5, 0.9, 0.99];
const LOGIT_LABELS = ['10⁻⁴', '10⁻³', '0.01', '0.1', '0.5', '0.9', '0.99'];

const MARGIN_LEFT_FIRST = 40;
const MARGIN_LEFT_OTHER = 8;
const MARGIN_RIGHT = 6;
const MARGIN_TOP = 6;
const MARGIN_BOTTOM = 17;

// Row specifications (no panel letters; bold colored Lysate/Pellet; organism SVGs)
const ROW_SPECS = [
  {
    key: 'scan',
    cls: 'slot-scan',
    customScan: true,
    pillLabel: 'Plaque scans',
  },
  {
    key: 'totalPhage',
    cls: 'slot-totalPhage',
    icon: 'assets/phage2.svg',
    iconAlt: 'Phage',
    title: 'Total phage',
    subHtml: 'BC freq in <span class="tag-pellet">Pellet</span>',
    pillLabel: 'Total phage (Pellet)',
  },
  {
    key: 'phageMuller',
    cls: 'slot-phageMuller',
    icon: 'assets/phage2.svg',
    iconAlt: 'Phage',
    title: 'Phage Muller',
    subHtml: '<span class="tag-lysate">Lysate</span>',
    pillLabel: 'Phage Muller (Lysate)',
  },
  {
    key: 'phagePelletMuller',
    cls: 'slot-phagePelletMuller',
    icon: 'assets/phage2.svg',
    iconAlt: 'Phage',
    title: 'Phage Muller',
    subHtml: '<span class="tag-pellet">Pellet</span><span class="big-ast">*</span>',
    pillLabel: 'Phage Muller (Pellet*)',
  },
  {
    key: 'hostMuller',
    cls: 'slot-hostMuller',
    icon: 'assets/bacteria2.svg',
    iconAlt: 'Host',
    title: 'Host Muller',
    subHtml: '<span class="tag-pellet">Pellet</span>',
    pillLabel: 'Host Muller (Pellet)',
  },
  {
    key: 'hostLysateMuller',
    cls: 'slot-hostLysateMuller',
    icon: 'assets/bacteria2.svg',
    iconAlt: 'Host',
    title: 'Host Muller',
    subHtml: '<span class="tag-lysate">Lysate</span><span class="big-ast">*</span>',
    pillLabel: 'Host Muller (Lysate*)',
  },
  {
    key: 'phageFreq',
    cls: 'slot-phageFreq',
    icon: 'assets/phage2.svg',
    iconAlt: 'Phage',
    title: 'Phage BC freq',
    subHtml: '<span class="tag-lysate">Lysate</span> (logit)',
    pillLabel: 'Phage BC freq (Lysate)',
  },
  {
    key: 'hostFreq',
    cls: 'slot-hostFreq',
    icon: 'assets/bacteria2.svg',
    iconAlt: 'Host',
    title: 'Host BC freq',
    subHtml: '<span class="tag-pellet">Pellet</span> (logit)',
    pillLabel: 'Host BC freq (Pellet)',
  },
  {
    key: 'hostLysis',
    cls: 'slot-hostLysis',
    icon: 'assets/bacteria2.svg',
    iconAlt: 'Host',
    title: 'Host log lysis',
    subHtml: 'log₁₀ ratio (−4..4)',
    pillLabel: 'Host log lysis',
  },
  {
    key: 'wgsPhage',
    cls: 'slot-wgsPhage',
    icon: 'assets/phage2.svg',
    iconAlt: 'Phage',
    title: 'Phage WGS',
    subHtml: 'Lambda (0–100%)',
    pillLabel: 'Phage WGS',
  },
  {
    key: 'wgsHost',
    cls: 'slot-wgsHost',
    icon: 'assets/bacteria2.svg',
    iconAlt: 'Host',
    title: 'Host WGS',
    subHtml: 'E. coli + plasmid',
    pillLabel: 'Host WGS',
  },
];

// Per-column DOM & plot state
const colState = {};
let resizeObserver = null;
let resizeRaf = null;

// Tooltip
const tooltip = document.getElementById('tooltip');

function showTooltipHtml(html, evt) {
  tooltip.innerHTML = html;
  tooltip.style.display = 'block';
  moveTooltip(evt);
}

function moveTooltip(evt) {
  let x = evt.clientX + 14;
  let y = evt.clientY + 14;
  const tw = tooltip.offsetWidth || 220;
  const th = tooltip.offsetHeight || 80;
  if (x + tw > window.innerWidth - 8) x = evt.clientX - tw - 10;
  if (y + th > window.innerHeight - 8) y = evt.clientY - th - 10;
  tooltip.style.left = `${Math.max(4, x)}px`;
  tooltip.style.top = `${Math.max(4, y)}px`;
}

function hideTooltip() {
  tooltip.style.display = 'none';
}

function logit(p) {
  const pc = Math.max(LOGIT_MIN, Math.min(LOGIT_MAX, p));
  return Math.log(pc / (1 - pc));
}

function formatFreq(v) {
  if (v === null || v === undefined || !Number.isFinite(v)) return '—';
  if (v === 0) return '0';
  if (v < 0.001) return v.toExponential(1);
  if (v < 0.01) return (v * 100).toFixed(2) + '%';
  return (v * 100).toFixed(1) + '%';
}

function formatR2(r2) {
  if (r2 === null || r2 === undefined) return '—';
  if (typeof r2 === 'number') return r2.toFixed(3);
  return String(r2);
}

function getBcColor(kind, bc) {
  return (barcodeColors[kind] && barcodeColors[kind][bc]) || '#808080';
}

function getWgsRowColor(r) {
  for (const g of WGS_LEGEND_GROUPS) {
    if (g.key === 'homol') continue;
    if (g.match(r)) return g.color;
  }
  if (r.in_homologous_segment === 'True') return '#333333';
  return WGS_DEFAULT_COLOR;
}

function encodeHitIndex(idx) {
  const r = (idx >> 16) & 255;
  const g = (idx >> 8) & 255;
  const b = idx & 255;
  return `rgb(${r},${g},${b})`;
}

function localXY(evt, el, targetW, targetH) {
  const rect = el.getBoundingClientRect();
  const sx = rect.width > 0 ? targetW / rect.width : 1;
  const sy = rect.height > 0 ? targetH / rect.height : 1;
  return [(evt.clientX - rect.left) * sx, (evt.clientY - rect.top) * sy];
}

function hitCanvasIndex(hitCanvas, cx, cy) {
  if (!hitCanvas) return 0;
  const hctx = hitCanvas.getContext('2d', { willReadFrequently: true });
  const px = Math.round(cx * DPR);
  const py = Math.round(cy * DPR);
  if (px < 0 || py < 0 || px >= hitCanvas.width || py >= hitCanvas.height) return 0;
  const data = hctx.getImageData(px, py, 1, 1).data;
  return (data[0] << 16) | (data[1] << 8) | data[2];
}

function indexAssociations(assocs) {
  mutToAssocs.clear();
  lineMutToAssocs.clear();
  bcToAssocs.clear();
  lineBcToAssocs.clear();
  for (const a of assocs) {
    if (!mutToAssocs.has(a.mutId)) mutToAssocs.set(a.mutId, []);
    mutToAssocs.get(a.mutId).push(a);

    const lmKey = `${a.line}||${a.mutId}`;
    if (!lineMutToAssocs.has(lmKey)) lineMutToAssocs.set(lmKey, []);
    lineMutToAssocs.get(lmKey).push(a);

    const bcKey = `${a.kind}||${a.bc}`;
    if (!bcToAssocs.has(bcKey)) bcToAssocs.set(bcKey, []);
    bcToAssocs.get(bcKey).push(a);

    const lbcKey = `${a.line}||${a.kind}||${a.bc}`;
    if (!lineBcToAssocs.has(lbcKey)) lineBcToAssocs.set(lbcKey, []);
    lineBcToAssocs.get(lbcKey).push(a);
  }
}

function populateBarcodeDatalist() {
  const dl = document.getElementById('bc-datalist');
  if (!dl) return;
  const opts = [];
  for (const bc of Object.keys(barcodeColors.host).sort()) {
    opts.push(`<option value="host:${bc}">Host</option>`);
  }
  for (const bc of Object.keys(barcodeColors.phage).sort()) {
    opts.push(`<option value="phage:${bc}">Phage</option>`);
  }
  dl.innerHTML = opts.join('');
}

function getLastVisiblePlotRowKey() {
  for (let i = ROW_SPECS.length - 1; i >= 0; i--) {
    const k = ROW_SPECS[i].key;
    if (k !== 'scan' && !collapsedRows.has(k)) return k;
  }
  return null;
}

// ============================================================================
// WGS filtering (exact token match for gene chips; broad substring for search)
// ============================================================================
function geneNameTokens(geneName) {
  if (!geneName) return [];
  return geneName
    .split(/[/,;\s]+/)
    .map(t => t.trim().toLowerCase())
    .filter(Boolean);
}

function matchesWgsFilter(row, kind) {
  if (kind === 'host' && !activeHostContigs.has(row.seq_id)) return false;

  if (assocOnlyFilter && !mutToAssocs.has(row.mutId)) return false;

  if (activeWgsCategories.size > 0) {
    const ok = WGS_LEGEND_GROUPS
      .filter(g => activeWgsCategories.has(g.key))
      .some(g => g.match(row));
    if (!ok) return false;
  }

  if (wgsGeneChip) {
    const target = wgsGeneChip.toLowerCase();
    const tokens = geneNameTokens(row.gene_name);
    if (!tokens.includes(target)) return false;
  } else if (wgsSearchQuery) {
    const q = wgsSearchQuery.toLowerCase();
    const hit =
      (row.gene_name && row.gene_name.toLowerCase().includes(q)) ||
      (row.locus_tag && row.locus_tag.toLowerCase().includes(q)) ||
      (row.gene_product && row.gene_product.toLowerCase().includes(q)) ||
      (row.mutId && row.mutId.toLowerCase().includes(q));
    if (!hit) return false;
  }

  return true;
}

// ============================================================================
// Init & Lazy Loading
// ============================================================================
async function init() {
  try {
    const resp = await fetch('data/focal_data.json');
    if (!resp.ok) throw new Error(`HTTP ${resp.status} loading focal_data.json`);
    const data = await resp.json();

    focalLines = data.lines;
    Object.assign(barcodeColors.host, data.barcodeColors.host);
    Object.assign(barcodeColors.phage, data.barcodeColors.phage);
    associations = data.associations || [];
    indexAssociations(associations);
    populateBarcodeDatalist();

    setupControls();
    visibleLines = focalLines;
    buildGridDOM();
    syncHiddenRowsUI();
    renderAllColumns();
    setupResizeObserver();
  } catch (err) {
    console.error(err);
    document.getElementById('columns-grid').innerHTML =
      `<div style="padding:24px;color:#b91c1c;font-weight:600;">Failed to load data/focal_data.json: ${err.message}</div>`;
  }
}

function setActiveTab(tab) {
  activeTab = tab;
  const isBrowser = tab === 'browser';
  document.getElementById('tab-browser-btn').classList.toggle('active', isBrowser);
  document.getElementById('tab-about-btn').classList.toggle('active', !isBrowser);
  document.getElementById('browser-header-controls').classList.toggle('hidden', !isBrowser);
  document.getElementById('wgs-filter-bar').classList.toggle('hidden', !isBrowser);
  document.getElementById('status-bar').classList.toggle('hidden', !isBrowser);
  document.getElementById('workspace').classList.toggle('hidden', !isBrowser);
  document.getElementById('about-section').classList.toggle('hidden', isBrowser);
  if (isBrowser) {
    syncHiddenRowsUI();
    requestAnimationFrame(() => renderAllColumns());
  } else {
    document.getElementById('hidden-rows-bar').classList.add('hidden');
    hideTooltip();
  }
}

async function toggleExtraLines() {
  const btn = document.getElementById('toggle-extra-btn');
  if (!extraLoaded) {
    btn.disabled = true;
    btn.textContent = 'Loading 14 lines…';
    try {
      const resp = await fetch('data/extra_lines_data.json');
      if (!resp.ok) throw new Error(`HTTP ${resp.status} loading extra_lines_data.json`);
      const extraData = await resp.json();
      extraLines = extraData.lines;
      Object.assign(barcodeColors.host, extraData.barcodeColors.host);
      Object.assign(barcodeColors.phage, extraData.barcodeColors.phage);
      populateBarcodeDatalist();
      extraLoaded = true;
    } catch (err) {
      console.error(err);
      btn.disabled = false;
      btn.textContent = 'Retry load 14 lines';
      alert(`Failed to load extra_lines_data.json: ${err.message}`);
      return;
    }
    btn.disabled = false;
  }

  showExtra = !showExtra;
  const scroller = document.getElementById('columns-scroll-container');
  const subtitle = document.getElementById('header-subtitle');

  if (showExtra) {
    visibleLines = focalLines.concat(extraLines);
    scroller.classList.remove('mode-6');
    scroller.classList.add('mode-20');
    btn.classList.add('active');
    btn.textContent = '← Show 6 focal only';
    subtitle.textContent = 'All 20 Lines (6 Focal WGS + 11 Other Coevolution + 3 Control) · Scroll right for extra lines';
  } else {
    visibleLines = focalLines;
    scroller.classList.remove('mode-20');
    scroller.classList.add('mode-6');
    btn.classList.remove('active');
    btn.textContent = 'Load other 14 lines →';
    subtitle.textContent = '6 Focal WGS Lines · Days 0–30 · Bidirectional Barcode ↔ Mutation Cross-Highlighting';
    scroller.scrollLeft = 0;
  }

  buildGridDOM();
  syncHiddenRowsUI();
  requestAnimationFrame(() => renderAllColumns());
}

function setupControls() {
  // Tabs
  document.getElementById('tab-browser-btn').addEventListener('click', () => setActiveTab('browser'));
  document.getElementById('tab-about-btn').addEventListener('click', () => setActiveTab('about'));

  // Load/toggle extra 14 lines
  document.getElementById('toggle-extra-btn').addEventListener('click', toggleExtraLines);

  // Barcode search
  const bcIn = document.getElementById('bc-search-input');
  const bcClr = document.getElementById('bc-search-clear');
  bcIn.addEventListener('change', () => {
    const raw = bcIn.value.trim();
    if (!raw) {
      selectedBarcode = null;
      updateAllOverlays();
      resetStatusBar();
      return;
    }
    if (raw.startsWith('host:')) {
      const bc = raw.slice(5);
      if (barcodeColors.host[bc]) selectBarcode(bc, 'host');
    } else if (raw.startsWith('phage:')) {
      const bc = raw.slice(6);
      if (barcodeColors.phage[bc]) selectBarcode(bc, 'phage');
    } else if (barcodeColors.host[raw]) {
      selectBarcode(raw, 'host');
    } else if (barcodeColors.phage[raw]) {
      selectBarcode(raw, 'phage');
    }
  });
  bcClr.addEventListener('click', () => {
    bcIn.value = '';
    selectedBarcode = null;
    updateAllOverlays();
    resetStatusBar();
  });

  // WGS free-text search (broad substring; clears active gene chip)
  const wgsIn = document.getElementById('wgs-search-input');
  const wgsClr = document.getElementById('wgs-search-clear');
  const presetBtns = document.querySelectorAll('.wgs-presets .chip-btn');

  wgsIn.addEventListener('input', () => {
    wgsSearchQuery = wgsIn.value.trim();
    if (wgsSearchQuery) {
      wgsGeneChip = '';
      presetBtns.forEach(b => b.classList.remove('active'));
    } else {
      wgsGeneChip = '';
      presetBtns.forEach(b => b.classList.toggle('active', b.dataset.gene === ''));
    }
    renderAllWgsRows();
  });

  wgsClr.addEventListener('click', () => {
    wgsIn.value = '';
    wgsSearchQuery = '';
    wgsGeneChip = '';
    presetBtns.forEach(b => b.classList.toggle('active', b.dataset.gene === ''));
    renderAllWgsRows();
  });

  // Exact gene_name token quick-filter chips
  presetBtns.forEach(btn => {
    btn.addEventListener('click', () => {
      const g = btn.dataset.gene;
      wgsGeneChip = g;
      wgsSearchQuery = '';
      wgsIn.value = '';
      presetBtns.forEach(b => b.classList.toggle('active', b === btn));
      renderAllWgsRows();
    });
  });

  // Host contig chips
  document.querySelectorAll('#host-contig-bar .chip-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      const cid = btn.dataset.contig;
      if (activeHostContigs.has(cid)) {
        if (activeHostContigs.size > 1) {
          activeHostContigs.delete(cid);
          btn.classList.remove('active');
        }
      } else {
        activeHostContigs.add(cid);
        btn.classList.add('active');
      }
      renderAllWgsRows();
    });
  });

  // Has BC assoc toggle
  const assocBtn = document.getElementById('assoc-only-btn');
  assocBtn.addEventListener('click', () => {
    assocOnlyFilter = !assocOnlyFilter;
    assocBtn.classList.toggle('active', assocOnlyFilter);
    renderAllWgsRows();
  });

  // Mutation category legend chips
  const legBar = document.getElementById('wgs-legend-bar');
  for (const g of WGS_LEGEND_GROUPS) {
    const item = document.createElement('span');
    item.className = 'legend-item';
    item.dataset.cat = g.key;
    item.innerHTML = `<span class="legend-swatch" style="background:${g.color}"></span>${g.label}`;
    item.title = 'Click to filter by mutation category';
    item.addEventListener('click', () => {
      if (activeWgsCategories.has(g.key)) {
        activeWgsCategories.delete(g.key);
      } else {
        activeWgsCategories.add(g.key);
      }
      syncLegendChipStyles();
      renderAllWgsRows();
    });
    legBar.appendChild(item);
  }

  // Details sidebar close -> re-render immediately after layout reflow
  document.getElementById('wgs-card-close').addEventListener('click', () => {
    closeDetailsSidebar(true);
  });

  // Escape key clears selections
  window.addEventListener('keydown', evt => {
    if (evt.key === 'Escape') {
      selectedBarcode = null;
      closeDetailsSidebar(true);
      document.getElementById('bc-search-input').value = '';
      updateAllOverlays();
      resetStatusBar();
    }
  });
}

function syncLegendChipStyles() {
  const anyActive = activeWgsCategories.size > 0;
  document.querySelectorAll('#wgs-legend-bar .legend-item').forEach(el => {
    const isAct = activeWgsCategories.has(el.dataset.cat);
    el.classList.toggle('active', isAct);
    el.classList.toggle('dimmed', anyActive && !isAct);
  });
}

function setupResizeObserver() {
  const scroller = document.getElementById('columns-scroll-container');
  const scheduleRerender = () => {
    if (activeTab !== 'browser') return;
    if (resizeRaf) cancelAnimationFrame(resizeRaf);
    resizeRaf = requestAnimationFrame(() => {
      resizeRaf = null;
      renderAllColumns();
    });
  };
  if (typeof ResizeObserver !== 'undefined') {
    resizeObserver = new ResizeObserver(scheduleRerender);
    resizeObserver.observe(scroller);
  }
  window.addEventListener('resize', scheduleRerender);
}

function resetStatusBar() {
  const el = document.getElementById('hover-status');
  if (selectedMut) {
    const lo = colState[selectedMut.sourceLine]?.lineObj;
    const label = lo ? lo.label : selectedMut.sourceLine;
    const mutAssocs = lineMutToAssocs.get(`${selectedMut.sourceLine}||${selectedMut.mutId}`) || [];
    el.innerHTML =
      `Pinned ${selectedMut.kind} mutation <b>${selectedMut.row.gene_name || selectedMut.mutId}</b> (${label})` +
      (mutAssocs.length ? ` — linked to barcode <b style="font-family:monospace">${mutAssocs.map(a => a.bc).join(', ')}</b>` : '.');
  } else if (selectedBarcode) {
    const anyAssocs = bcToAssocs.get(`${selectedBarcode.kind}||${selectedBarcode.bc}`) || [];
    el.innerHTML =
      `Pinned ${selectedBarcode.kind} barcode <b style="font-family:monospace">${selectedBarcode.bc}</b>` +
      (anyAssocs.length ? ` — ${anyAssocs.length} linked mutation association(s) highlighted in WGS rows.` : '.');
  } else {
    el.textContent =
      'Hover over any Muller band, barcode trajectory, or WGS mutation to cross-highlight across lines and linked mutation↔barcode pairs. Click to pin selection.';
  }
}

// ============================================================================
// Collapsible Rows
// ============================================================================
function setRowCollapsed(rowKey, isCollapsed) {
  if (isCollapsed) collapsedRows.add(rowKey);
  else collapsedRows.delete(rowKey);

  document.querySelectorAll(`[data-row-key="${rowKey}"]`).forEach(el => {
    el.classList.toggle('row-hidden', isCollapsed);
  });
  syncHiddenRowsUI();
  requestAnimationFrame(() => renderAllColumns());
}

function syncHiddenRowsUI() {
  const bar = document.getElementById('hidden-rows-bar');
  if (!bar) return;
  if (activeTab !== 'browser' || collapsedRows.size === 0) {
    bar.classList.add('hidden');
    bar.innerHTML = '';
    return;
  }
  bar.classList.remove('hidden');
  bar.innerHTML = '';

  const lbl = document.createElement('span');
  lbl.className = 'hidden-rows-label';
  lbl.textContent = 'Hidden rows:';
  bar.appendChild(lbl);

  for (const spec of ROW_SPECS) {
    if (!collapsedRows.has(spec.key)) continue;
    const pill = document.createElement('button');
    pill.className = 'restore-row-pill';
    pill.title = `Show ${spec.pillLabel}`;
    pill.innerHTML = `<span>+</span><span>${spec.pillLabel}</span>`;
    pill.addEventListener('click', () => setRowCollapsed(spec.key, false));
    bar.appendChild(pill);
  }

  if (collapsedRows.size > 1) {
    const showAllBtn = document.createElement('button');
    showAllBtn.className = 'restore-all-btn';
    showAllBtn.textContent = 'Show all';
    showAllBtn.addEventListener('click', () => {
      for (const k of Array.from(collapsedRows)) {
        collapsedRows.delete(k);
        document.querySelectorAll(`[data-row-key="${k}"]`).forEach(el => el.classList.remove('row-hidden'));
      }
      syncHiddenRowsUI();
      requestAnimationFrame(() => renderAllColumns());
    });
    bar.appendChild(showAllBtn);
  }
}

// ============================================================================
// DOM Construction
// ============================================================================
function createPlotSlot(cls, rowKey, interactive) {
  const el = document.createElement('div');
  el.className = `plot-slot ${cls}`;
  el.dataset.rowKey = rowKey;
  if (collapsedRows.has(rowKey)) el.classList.add('row-hidden');

  const canvas = document.createElement('canvas');
  canvas.className = 'vis-canvas';
  el.appendChild(canvas);

  let hitCanvas = null;
  let svg = null;
  if (interactive) {
    hitCanvas = document.createElement('canvas');
    hitCanvas.className = 'hit-canvas';
    el.appendChild(hitCanvas);

    svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    svg.setAttribute('class', 'overlay-svg');
    svg.setAttribute('preserveAspectRatio', 'none');
    el.appendChild(svg);
    el.style.cursor = 'pointer';
  }
  return { el, canvas, hitCanvas, svg, W: 0, H: 0, xScale: null, yScale: null, mLeft: 6, mRight: 6, mTop: 6, mBottom: 16, filteredRows: [], badge: null };
}

function createPlaceholderSlot(cls, rowKey, text) {
  const el = document.createElement('div');
  el.className = `plot-slot ${cls} is-placeholder`;
  el.dataset.rowKey = rowKey;
  if (collapsedRows.has(rowKey)) el.classList.add('row-hidden');
  el.textContent = text;
  return { el, placeholder: true, canvas: null, hitCanvas: null, svg: null, W: 0, H: 0 };
}

function buildGridDOM() {
  const grid = document.getElementById('columns-grid');
  grid.innerHTML = '';
  for (const k of Object.keys(colState)) delete colState[k];

  // Sticky left row-label column
  const labelsCol = document.createElement('div');
  labelsCol.className = 'row-labels-col';
  const sp = document.createElement('div');
  sp.className = 'rl-spacer';
  sp.textContent = '';
  labelsCol.appendChild(sp);

  for (const spec of ROW_SPECS) {
    const cell = document.createElement('div');
    cell.className = `rl-cell ${spec.cls}`;
    cell.dataset.rowKey = spec.key;
    if (collapsedRows.has(spec.key)) cell.classList.add('row-hidden');

    if (spec.customScan) {
      const scanWrap = document.createElement('div');
      scanWrap.className = 'rl-scan-layout';
      scanWrap.innerHTML =
        `<div class="rl-scan-left">Plaque<br>scans</div>` +
        `<div class="rl-scan-right">` +
        `<span>ΔFC - lamB</span>` +
        `<span>ΔBC - ompF</span>` +
        `<span>ΔBF - ompC</span>` +
        `</div>`;
      cell.appendChild(scanWrap);
    } else {
      const iconWrap = document.createElement('div');
      iconWrap.className = 'rl-icon-wrap';
      if (spec.icon) {
        const img = document.createElement('img');
        img.className = 'rl-icon';
        img.src = spec.icon;
        img.alt = spec.iconAlt || '';
        iconWrap.appendChild(img);
      }
      cell.appendChild(iconWrap);

      const textDiv = document.createElement('div');
      textDiv.className = 'rl-text';
      textDiv.innerHTML = `<span class="rl-title">${spec.title}</span><span class="rl-sub">${spec.subHtml}</span>`;
      cell.appendChild(textDiv);
    }

    const collapseBtn = document.createElement('button');
    collapseBtn.className = 'rl-collapse-btn';
    collapseBtn.textContent = '−';
    collapseBtn.title = `Hide ${spec.pillLabel}`;
    collapseBtn.setAttribute('aria-label', `Hide ${spec.pillLabel}`);
    collapseBtn.addEventListener('click', () => setRowCollapsed(spec.key, true));
    cell.appendChild(collapseBtn);

    labelsCol.appendChild(cell);
  }
  grid.appendChild(labelsCol);

  // Line columns
  const focalSet = new Set(focalLines.map(l => l.key));
  visibleLines.forEach((lineObj, colIdx) => {
    const isFirstCol = colIdx === 0;
    const isExtraStart = colIdx === focalLines.length && showExtra;
    const col = document.createElement('div');
    col.className = 'line-col';
    if (focalSet.has(lineObj.key)) col.classList.add('is-focal');
    if (lineObj.isControl) col.classList.add('is-control');
    if (isExtraStart) col.classList.add('is-extra-start');

    const hdr = document.createElement('div');
    hdr.className = 'line-col-header';
    hdr.innerHTML = `<span>${lineObj.label}</span>`;
    col.appendChild(hdr);

    const st = { lineObj, isFirstCol };

    // Plaque scan
    if (lineObj.scanImg) {
      const scanEl = document.createElement('div');
      scanEl.className = 'plot-slot slot-scan is-scan';
      scanEl.dataset.rowKey = 'scan';
      if (collapsedRows.has('scan')) scanEl.classList.add('row-hidden');
      const img = document.createElement('img');
      img.src = lineObj.scanImg;
      img.alt = `${lineObj.label} plaque scan`;
      scanEl.appendChild(img);
      col.appendChild(scanEl);
      st.scan = { el: scanEl, placeholder: true };
    } else {
      st.scan = createPlaceholderSlot('slot-scan', 'scan', 'Control (no phage)');
      col.appendChild(st.scan.el);
    }

    // Total phage BC freq in pellet
    if (!lineObj.isControl && lineObj.totalPhageFreq.days.length > 0) {
      st.totalPhage = createPlotSlot('slot-totalPhage', 'totalPhage', false);
      col.appendChild(st.totalPhage.el);
    } else {
      st.totalPhage = createPlaceholderSlot('slot-totalPhage', 'totalPhage', lineObj.isControl ? 'No phage' : 'No data');
      col.appendChild(st.totalPhage.el);
    }

    // Phage Muller (Lysate)
    if (!lineObj.isControl && lineObj.phageMuller.days.length > 0) {
      st.phageMuller = createPlotSlot('slot-phageMuller', 'phageMuller', true);
      col.appendChild(st.phageMuller.el);
      bindBarcodeSlotEvents(st.phageMuller, lineObj.key, 'phage', 'muller', 'phageMuller');
    } else {
      st.phageMuller = createPlaceholderSlot('slot-phageMuller', 'phageMuller', lineObj.isControl ? 'No phage' : 'No data');
      col.appendChild(st.phageMuller.el);
    }

    // Phage Muller (Pellet*) — hidden by default
    if (!lineObj.isControl && lineObj.phagePelletMuller && lineObj.phagePelletMuller.days.length > 0) {
      st.phagePelletMuller = createPlotSlot('slot-phagePelletMuller', 'phagePelletMuller', true);
      col.appendChild(st.phagePelletMuller.el);
      bindBarcodeSlotEvents(st.phagePelletMuller, lineObj.key, 'phage', 'muller', 'phagePelletMuller');
    } else {
      st.phagePelletMuller = createPlaceholderSlot('slot-phagePelletMuller', 'phagePelletMuller', lineObj.isControl ? 'No phage' : 'No data');
      col.appendChild(st.phagePelletMuller.el);
    }

    // Host Muller (Pellet)
    st.hostMuller = createPlotSlot('slot-hostMuller', 'hostMuller', true);
    col.appendChild(st.hostMuller.el);
    bindBarcodeSlotEvents(st.hostMuller, lineObj.key, 'host', 'muller', 'hostMuller');

    // Host Muller (Lysate*)
    if (!lineObj.isControl && lineObj.hostLysateMuller && lineObj.hostLysateMuller.days.length > 0) {
      st.hostLysateMuller = createPlotSlot('slot-hostLysateMuller', 'hostLysateMuller', true);
      col.appendChild(st.hostLysateMuller.el);
      bindBarcodeSlotEvents(st.hostLysateMuller, lineObj.key, 'host', 'muller', 'hostLysateMuller');
    } else {
      st.hostLysateMuller = createPlaceholderSlot('slot-hostLysateMuller', 'hostLysateMuller', lineObj.isControl ? 'No phage' : 'No data');
      col.appendChild(st.hostLysateMuller.el);
    }

    // Phage BC freq (Lysate, logit)
    if (!lineObj.isControl && lineObj.phageFreq.series.length > 0) {
      st.phageFreq = createPlotSlot('slot-phageFreq', 'phageFreq', true);
      col.appendChild(st.phageFreq.el);
      bindBarcodeSlotEvents(st.phageFreq, lineObj.key, 'phage', 'freq', 'phageFreq');
    } else {
      st.phageFreq = createPlaceholderSlot('slot-phageFreq', 'phageFreq', lineObj.isControl ? 'No phage' : 'No data');
      col.appendChild(st.phageFreq.el);
    }

    // Host BC freq (Pellet, logit)
    st.hostFreq = createPlotSlot('slot-hostFreq', 'hostFreq', true);
    col.appendChild(st.hostFreq.el);
    bindBarcodeSlotEvents(st.hostFreq, lineObj.key, 'host', 'freq', 'hostFreq');

    // Host log lysis ratio
    if (!lineObj.isControl && lineObj.hostLysis.series.length > 0) {
      st.hostLysis = createPlotSlot('slot-hostLysis', 'hostLysis', true);
      col.appendChild(st.hostLysis.el);
      bindBarcodeSlotEvents(st.hostLysis, lineObj.key, 'host', 'lysis', 'hostLysis');
    } else {
      st.hostLysis = createPlaceholderSlot('slot-hostLysis', 'hostLysis', lineObj.isControl ? 'No phage' : 'No data');
      col.appendChild(st.hostLysis.el);
    }

    // Phage WGS
    if (lineObj.wgsPhage) {
      st.wgsPhage = createPlotSlot('slot-wgsPhage', 'wgsPhage', true);
      col.appendChild(st.wgsPhage.el);
      bindWgsSlotEvents(st.wgsPhage, lineObj.key, 'phage');
    } else {
      st.wgsPhage = createPlaceholderSlot('slot-wgsPhage', 'wgsPhage', lineObj.isControl ? 'Control (no phage)' : 'No WGS');
      col.appendChild(st.wgsPhage.el);
    }

    // Host WGS
    if (lineObj.wgsHost) {
      st.wgsHost = createPlotSlot('slot-wgsHost', 'wgsHost', true);
      col.appendChild(st.wgsHost.el);
      bindWgsSlotEvents(st.wgsHost, lineObj.key, 'host');
    } else {
      st.wgsHost = createPlaceholderSlot('slot-wgsHost', 'wgsHost', 'No WGS');
      col.appendChild(st.wgsHost.el);
    }

    colState[lineObj.key] = st;
    grid.appendChild(col);
  });
}

// ============================================================================
// Canvas Sizing & Axis Helpers
// ============================================================================
function sizeSlotCanvases(slot, rowKey, isFirstCol) {
  if (!slot || slot.placeholder || !slot.canvas || collapsedRows.has(rowKey)) return false;
  const rect = slot.el.getBoundingClientRect();
  if (rect.width === 0 || rect.height === 0) return false;
  const W = Math.max(40, Math.round(rect.width));
  const H = Math.max(30, Math.round(rect.height));
  slot.W = W;
  slot.H = H;
  slot.mLeft = isFirstCol ? MARGIN_LEFT_FIRST : MARGIN_LEFT_OTHER;
  slot.mRight = MARGIN_RIGHT;
  slot.mTop = MARGIN_TOP;
  slot.mBottom = MARGIN_BOTTOM;

  slot.canvas.width = Math.round(W * DPR);
  slot.canvas.height = Math.round(H * DPR);
  if (slot.hitCanvas) {
    slot.hitCanvas.width = Math.round(W * DPR);
    slot.hitCanvas.height = Math.round(H * DPR);
  }
  if (slot.svg) {
    slot.svg.setAttribute('width', W);
    slot.svg.setAttribute('height', H);
    slot.svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  }
  return true;
}

function drawOmpFLine(ctx, xScale, mTop, H, mBottom, switchDay) {
  if (switchDay === null || switchDay === undefined) return;
  const x = xScale(switchDay);
  ctx.save();
  ctx.globalAlpha = 0.65;
  ctx.strokeStyle = '#0f172a';
  ctx.lineWidth = 1.25;
  ctx.setLineDash([4, 3]);
  ctx.beginPath();
  ctx.moveTo(x, mTop);
  ctx.lineTo(x, H - mBottom);
  ctx.stroke();
  ctx.restore();
}

function drawAxesFrame(ctx, slot, yTicks, showXLabels) {
  const { W, H, mLeft, mRight, mTop, mBottom, xScale, yScale } = slot;
  const xEnd = W - mRight;
  const yBot = H - mBottom;

  ctx.save();
  ctx.strokeStyle = '#94a3b8';
  ctx.lineWidth = 1.0;

  // Grey y-axis and x-axis lines
  ctx.beginPath();
  ctx.moveTo(mLeft, mTop);
  ctx.lineTo(mLeft, yBot);
  ctx.lineTo(xEnd, yBot);
  ctx.stroke();

  // Small outward y-axis ticks on every column matching yTicks
  if (yTicks) {
    ctx.beginPath();
    for (const [val] of yTicks) {
      const y = yScale(val);
      ctx.moveTo(mLeft - 3.5, y);
      ctx.lineTo(mLeft, y);
    }
    ctx.stroke();

    if (mLeft >= MARGIN_LEFT_FIRST) {
      ctx.fillStyle = '#334155';
      ctx.font = '9.5px -apple-system, sans-serif';
      ctx.textAlign = 'right';
      ctx.textBaseline = 'middle';
      for (const [val, lbl] of yTicks) {
        ctx.fillText(lbl, mLeft - 5.5, yScale(val));
      }
    }
  }

  // Small outward x-axis ticks on every plot at Days 0, 10, 20, 30
  ctx.beginPath();
  for (const d of [0, 10, 20, 30]) {
    const x = xScale(d);
    ctx.moveTo(x, yBot);
    ctx.lineTo(x, yBot + 3.5);
  }
  ctx.stroke();

  if (showXLabels) {
    ctx.fillStyle = '#475569';
    ctx.font = '9px -apple-system, sans-serif';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    for (const d of [0, 10, 20, 30]) {
      ctx.fillText(String(d), xScale(d), yBot + 5);
    }
  }
  ctx.restore();
}

// ============================================================================
// Row Renderers
// ============================================================================
function renderAllColumns() {
  if (activeTab !== 'browser') return;
  const lastRowKey = getLastVisiblePlotRowKey();
  for (const lineObj of visibleLines) {
    const st = colState[lineObj.key];
    if (!st) continue;
    renderTotalPhageSlot(st, lastRowKey === 'totalPhage');
    renderMullerSlot(st, 'phageMuller', lineObj.phageMuller, 'phage', lastRowKey === 'phageMuller');
    renderMullerSlot(st, 'phagePelletMuller', lineObj.phagePelletMuller, 'phage', lastRowKey === 'phagePelletMuller');
    renderMullerSlot(st, 'hostMuller', lineObj.hostMuller, 'host', lastRowKey === 'hostMuller');
    renderMullerSlot(st, 'hostLysateMuller', lineObj.hostLysateMuller, 'host', lastRowKey === 'hostLysateMuller');
    renderLogitFreqSlot(st, 'phageFreq', lineObj.phageFreq, 'phage', lastRowKey === 'phageFreq');
    renderLogitFreqSlot(st, 'hostFreq', lineObj.hostFreq, 'host', lastRowKey === 'hostFreq');
    renderHostLysisSlot(st, lastRowKey === 'hostLysis');
    renderWgsSlot(st, 'wgsPhage', lineObj.wgsPhage, 'phage', lastRowKey === 'wgsPhage');
    renderWgsSlot(st, 'wgsHost', lineObj.wgsHost, 'host', lastRowKey === 'wgsHost');
  }
  updateAllOverlays();
}

function renderAllWgsRows() {
  const lastRowKey = getLastVisiblePlotRowKey();
  for (const lineObj of visibleLines) {
    const st = colState[lineObj.key];
    if (!st) continue;
    renderWgsSlot(st, 'wgsPhage', lineObj.wgsPhage, 'phage', lastRowKey === 'wgsPhage');
    renderWgsSlot(st, 'wgsHost', lineObj.wgsHost, 'host', lastRowKey === 'wgsHost');
  }
  updateAllOverlays();
}

function renderTotalPhageSlot(st, showXLabels) {
  const slot = st.totalPhage;
  if (!sizeSlotCanvases(slot, 'totalPhage', st.isFirstCol)) return;
  const { W, H, mLeft, mRight, mTop, mBottom } = slot;
  const xScale = d3.scaleLinear([0, 30], [mLeft, W - mRight]);
  const yScale = d3.scaleLog([1e-4, 1], [H - mBottom, mTop]);
  slot.xScale = xScale;
  slot.yScale = yScale;

  const ctx = slot.canvas.getContext('2d');
  ctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  ctx.clearRect(0, 0, W, H);

  ctx.strokeStyle = '#e2e8f0';
  ctx.lineWidth = 0.5;
  for (const yv of [1e-4, 1e-3, 1e-2, 1e-1, 1]) {
    const y = yScale(yv);
    ctx.beginPath();
    ctx.moveTo(mLeft, y);
    ctx.lineTo(W - mRight, y);
    ctx.stroke();
  }

  const tp = st.lineObj.totalPhageFreq;
  if (tp.days.length > 0) {
    ctx.strokeStyle = '#1e293b';
    ctx.lineWidth = 1.25;
    ctx.beginPath();
    tp.days.forEach((d, i) => {
      const x = xScale(d);
      const y = yScale(Math.max(1e-4, Math.min(1, tp.freqs[i])));
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    });
    ctx.stroke();
  }

  drawOmpFLine(ctx, xScale, mTop, H, mBottom, st.lineObj.ompFSwitchDay);
  drawAxesFrame(ctx, slot, [[1e-4, '10⁻⁴'], [1e-2, '10⁻²'], [1, '1']], showXLabels);
}

function renderMullerSlot(st, slotKey, mullerData, kind, showXLabels) {
  const slot = st[slotKey];
  if (!sizeSlotCanvases(slot, slotKey, st.isFirstCol)) return;
  const { W, H, mLeft, mRight, mTop, mBottom } = slot;
  const xScale = d3.scaleLinear([0, 30], [mLeft, W - mRight]);
  const yScale = d3.scaleLinear([0, 1], [H - mBottom, mTop]);
  slot.xScale = xScale;
  slot.yScale = yScale;

  const ctx = slot.canvas.getContext('2d');
  ctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  ctx.clearRect(0, 0, W, H);

  const hctx = slot.hitCanvas.getContext('2d', { willReadFrequently: true });
  hctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  hctx.fillStyle = '#000000';
  hctx.fillRect(0, 0, W, H);

  const { days, layers } = mullerData;
  if (days.length >= 2) {
    layers.forEach((lay, idx) => {
      const color = getBcColor(kind, lay.bc);
      const drawPoly = (c, fill, stroke, lw) => {
        c.beginPath();
        for (let i = 0; i < days.length; i++) {
          const x = xScale(days[i]);
          const y = yScale(Math.min(1, lay.y1[i]));
          if (i === 0) c.moveTo(x, y);
          else c.lineTo(x, y);
        }
        for (let i = days.length - 1; i >= 0; i--) {
          c.lineTo(xScale(days[i]), yScale(Math.min(1, lay.y0[i])));
        }
        c.closePath();
        c.fillStyle = fill;
        c.fill();
        if (stroke) {
          c.strokeStyle = stroke;
          c.lineWidth = lw;
          c.stroke();
        }
      };
      drawPoly(ctx, color, 'rgba(255,255,255,0.28)', 0.35);
      drawPoly(hctx, encodeHitIndex(idx + 1), null, 0);
    });
  }

  drawOmpFLine(ctx, xScale, mTop, H, mBottom, st.lineObj.ompFSwitchDay);
  drawAxesFrame(ctx, slot, [[0, '0'], [0.5, '0.5'], [1, '1']], showXLabels);
}

function renderLogitFreqSlot(st, slotKey, freqData, kind, showXLabels) {
  const slot = st[slotKey];
  if (!freqData || !sizeSlotCanvases(slot, slotKey, st.isFirstCol)) return;
  const { W, H, mLeft, mRight, mTop, mBottom } = slot;
  const xScale = d3.scaleLinear([0, 30], [mLeft, W - mRight]);
  const yScale = d3.scaleLinear([logit(LOGIT_MIN), logit(LOGIT_MAX)], [H - mBottom, mTop]);
  slot.xScale = xScale;
  slot.yScale = yScale;

  const ctx = slot.canvas.getContext('2d');
  ctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  ctx.clearRect(0, 0, W, H);

  const hctx = slot.hitCanvas.getContext('2d', { willReadFrequently: true });
  hctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  hctx.fillStyle = '#000000';
  hctx.fillRect(0, 0, W, H);

  ctx.strokeStyle = '#e2e8f0';
  ctx.lineWidth = 0.5;
  for (const yt of LOGIT_TICKS) {
    const y = yScale(logit(yt));
    ctx.beginPath();
    ctx.moveTo(mLeft, y);
    ctx.lineTo(W - mRight, y);
    ctx.stroke();
  }

  const { days, series } = freqData;
  if (days.length > 0) {
    series.forEach((s, idx) => {
      const color = getBcColor(kind, s.bc);
      const pts = [];
      for (let i = 0; i < days.length; i++) {
        const v = s.ys[i];
        if (v !== null && v !== undefined && Number.isFinite(v)) {
          pts.push([xScale(days[i]), yScale(logit(v))]);
        }
      }
      if (pts.length === 0) return;

      ctx.save();
      ctx.globalAlpha = 0.68;
      ctx.strokeStyle = color;
      ctx.lineWidth = 0.8;
      ctx.beginPath();
      pts.forEach(([x, y], pi) => {
        if (pi === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      });
      ctx.stroke();
      ctx.restore();

      hctx.strokeStyle = encodeHitIndex(idx + 1);
      hctx.lineWidth = 5;
      hctx.beginPath();
      pts.forEach(([x, y], pi) => {
        if (pi === 0) hctx.moveTo(x, y);
        else hctx.lineTo(x, y);
      });
      hctx.stroke();
    });
  }

  drawOmpFLine(ctx, xScale, mTop, H, mBottom, st.lineObj.ompFSwitchDay);
  const yTicks = LOGIT_TICKS.map((t, i) => [logit(t), LOGIT_LABELS[i]]);
  drawAxesFrame(ctx, slot, yTicks, showXLabels);
}

function renderHostLysisSlot(st, showXLabels) {
  const slot = st.hostLysis;
  if (!sizeSlotCanvases(slot, 'hostLysis', st.isFirstCol)) return;
  const { W, H, mLeft, mRight, mTop, mBottom } = slot;
  const xScale = d3.scaleLinear([0, 30], [mLeft, W - mRight]);
  const yScale = d3.scaleLinear([-4.15, 4.15], [H - mBottom, mTop]);
  slot.xScale = xScale;
  slot.yScale = yScale;

  const ctx = slot.canvas.getContext('2d');
  ctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  ctx.clearRect(0, 0, W, H);

  const hctx = slot.hitCanvas.getContext('2d', { willReadFrequently: true });
  hctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  hctx.fillStyle = '#000000';
  hctx.fillRect(0, 0, W, H);

  ctx.strokeStyle = '#e2e8f0';
  ctx.lineWidth = 0.5;
  for (const yt of [-4, -2, 2, 4]) {
    const y = yScale(yt);
    ctx.beginPath();
    ctx.moveTo(mLeft, y);
    ctx.lineTo(W - mRight, y);
    ctx.stroke();
  }
  ctx.save();
  ctx.strokeStyle = '#64748b';
  ctx.lineWidth = 0.7;
  ctx.setLineDash([2, 2]);
  ctx.beginPath();
  ctx.moveTo(mLeft, yScale(0));
  ctx.lineTo(W - mRight, yScale(0));
  ctx.stroke();
  ctx.restore();

  const { days, series } = st.lineObj.hostLysis;
  if (days.length > 0) {
    series.forEach((s, idx) => {
      const color = getBcColor('host', s.bc);
      const segments = [];
      let cur = [];
      for (let i = 0; i < days.length; i++) {
        const v = s.ys[i];
        if (v !== null && v !== undefined && Number.isFinite(v)) {
          const yc = Math.max(-4, Math.min(4, v));
          cur.push([xScale(days[i]), yScale(yc)]);
        } else if (cur.length > 0) {
          segments.push(cur);
          cur = [];
        }
      }
      if (cur.length > 0) segments.push(cur);
      if (segments.length === 0) return;

      ctx.save();
      ctx.globalAlpha = 0.65;
      ctx.strokeStyle = color;
      ctx.lineWidth = 0.75;
      hctx.strokeStyle = encodeHitIndex(idx + 1);
      hctx.lineWidth = 5;

      for (const seg of segments) {
        if (seg.length === 1) continue;
        ctx.beginPath();
        hctx.beginPath();
        seg.forEach(([x, y], pi) => {
          if (pi === 0) { ctx.moveTo(x, y); hctx.moveTo(x, y); }
          else { ctx.lineTo(x, y); hctx.lineTo(x, y); }
        });
        ctx.stroke();
        hctx.stroke();
      }
      ctx.restore();
    });
  }

  drawOmpFLine(ctx, xScale, mTop, H, mBottom, st.lineObj.ompFSwitchDay);
  drawAxesFrame(ctx, slot, [[-4, '-4'], [-2, '-2'], [0, '0'], [2, '2'], [4, '4']], showXLabels);
}

function renderWgsSlot(st, slotKey, wgsObj, kind, showXLabels) {
  const slot = st[slotKey];
  if (!wgsObj || !sizeSlotCanvases(slot, slotKey, st.isFirstCol)) return;
  const { W, H, mLeft, mRight, mTop, mBottom } = slot;
  const xScale = d3.scaleLinear([0, 30], [mLeft, W - mRight]);
  const yScale = d3.scaleLinear([0, 1], [H - mBottom, mTop]);
  slot.xScale = xScale;
  slot.yScale = yScale;

  const filtered = wgsObj.rows.filter(r => matchesWgsFilter(r, kind));
  slot.filteredRows = filtered;

  const ctx = slot.canvas.getContext('2d');
  ctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  ctx.clearRect(0, 0, W, H);

  const hctx = slot.hitCanvas.getContext('2d', { willReadFrequently: true });
  hctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  hctx.fillStyle = '#000000';
  hctx.fillRect(0, 0, W, H);

  ctx.strokeStyle = '#e2e8f0';
  ctx.lineWidth = 0.5;
  for (const yf of [0.25, 0.5, 0.75, 1.0]) {
    const y = yScale(yf);
    ctx.beginPath();
    ctx.moveTo(mLeft, y);
    ctx.lineTo(W - mRight, y);
    ctx.stroke();
  }

  const allDays = [0, ...wgsObj.days];
  filtered.forEach((row, idx) => {
    const color = getWgsRowColor(row);
    const pts = [];
    for (const d of allDays) {
      const v = row.freqs[String(d)];
      if (v !== undefined && v !== null && Number.isFinite(v)) {
        pts.push([xScale(d), yScale(v)]);
      }
    }
    if (pts.length === 0) return;

    const hasAssoc = lineMutToAssocs.has(`${st.lineObj.key}||${row.mutId}`);
    ctx.save();
    ctx.globalAlpha = hasAssoc ? 0.92 : 0.68;
    ctx.strokeStyle = color;
    ctx.lineWidth = hasAssoc ? 1.35 : 0.95;
    ctx.beginPath();
    pts.forEach(([x, y], pi) => {
      if (pi === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    });
    ctx.stroke();
    ctx.fillStyle = color;
    for (const [x, y] of pts) {
      ctx.beginPath();
      ctx.arc(x, y, hasAssoc ? 1.9 : 1.1, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();

    hctx.strokeStyle = encodeHitIndex(idx + 1);
    hctx.fillStyle = encodeHitIndex(idx + 1);
    hctx.lineWidth = 6;
    hctx.beginPath();
    pts.forEach(([x, y], pi) => {
      if (pi === 0) hctx.moveTo(x, y);
      else hctx.lineTo(x, y);
    });
    hctx.stroke();
    for (const [x, y] of pts) {
      hctx.beginPath();
      hctx.arc(x, y, 4, 0, Math.PI * 2);
      hctx.fill();
    }
  });

  drawOmpFLine(ctx, xScale, mTop, H, mBottom, st.lineObj.ompFSwitchDay);
  drawAxesFrame(ctx, slot, [[0, '0%'], [0.5, '50%'], [1, '100%']], showXLabels);
}

// ============================================================================
// Event Binding: Barcodes (Muller, Logit Freq in Lysate/Pellet, Log Lysis Ratio)
// ============================================================================
function findWgsRow(lineKey, kind, mutId) {
  const lo = visibleLines.find(l => l.key === lineKey) || colState[lineKey]?.lineObj;
  if (!lo) return null;
  const wObj = kind === 'phage' ? lo.wgsPhage : lo.wgsHost;
  if (!wObj) return null;
  return wObj.rows.find(r => r.mutId === mutId) || null;
}

function formatMutTooltipBlock(row, r2) {
  const color = getWgsRowColor(row);
  const aaText = (row.aa_ref_seq || row.aa_new_seq) ? ` (${row.aa_ref_seq}→${row.aa_new_seq})` : '';
  const vals = Object.values(row.freqs).filter(v => Number.isFinite(v));
  const maxF = vals.length ? Math.max(...vals) : 0;
  return (
    `<div class="tt-mut-block">` +
    `<div class="tt-title"><span class="swatch-box" style="background:${color}"></span>${row.gene_name || row.locus_tag || 'intergenic'} · r²=${formatR2(r2)}</div>` +
    `<div>${row.type}${aaText} · pos ${row.position.toLocaleString()} · peak <b>${formatFreq(maxF)}</b></div>` +
    (row.gene_product ? `<div class="tt-mut-prod">${row.gene_product}</div>` : '') +
    `</div>`
  );
}

function getFreqFractionLabel(slotKey) {
  if (slotKey === 'phageFreq') return 'Lysate';
  if (slotKey === 'hostFreq') return 'Pellet';
  return '';
}

function bindBarcodeSlotEvents(slot, lineKey, kind, mode, slotKey) {
  slot.el.addEventListener('mousemove', evt => {
    const [cx, cy] = localXY(evt, slot.el, slot.W, slot.H);
    const idx = hitCanvasIndex(slot.hitCanvas, cx, cy);
    if (idx === 0) {
      if (hoveredBarcode) {
        hoveredBarcode = null;
        updateAllOverlays();
      }
      hideTooltip();
      resetStatusBar();
      return;
    }

    const lineObj = colState[lineKey]?.lineObj;
    if (!lineObj) return;

    let bc = null;
    let extraLine = '';
    if (mode === 'muller') {
      const mData = lineObj[slotKey];
      const lay = mData.layers[idx - 1];
      if (!lay) return;
      bc = lay.bc;
      const maxF = Math.max(...lay.freqs);
      extraLine = `Peak freq: <b>${formatFreq(maxF)}</b>`;
    } else if (mode === 'freq') {
      const fData = lineObj[slotKey];
      const s = fData.series[idx - 1];
      if (!s) return;
      bc = s.bc;
      const vals = s.ys.filter(v => v !== null && v !== undefined);
      const frac = getFreqFractionLabel(slotKey);
      extraLine = vals.length ? `Peak freq (${frac}): <b>${formatFreq(Math.max(...vals))}</b>` : '';
    } else if (mode === 'lysis') {
      const s = lineObj.hostLysis.series[idx - 1];
      if (!s) return;
      bc = s.bc;
      const vals = s.ys.filter(v => v !== null && v !== undefined);
      extraLine = vals.length ? `Log LR range: <b>${Math.min(...vals).toFixed(2)} to ${Math.max(...vals).toFixed(2)}</b>` : '';
    }

    if (!hoveredBarcode || hoveredBarcode.bc !== bc || hoveredBarcode.kind !== kind || hoveredBarcode.sourceLine !== lineKey) {
      hoveredBarcode = { bc, kind, sourceLine: lineKey };
      updateAllOverlays();
    }

    const color = getBcColor(kind, bc);
    const lineAssocs = lineBcToAssocs.get(`${lineKey}||${kind}||${bc}`) || [];
    const anyAssocs = bcToAssocs.get(`${kind}||${bc}`) || [];
    let assocHtml = '';
    if (lineAssocs.length > 0) {
      assocHtml = `<div class="tt-assoc"><b>Linked mutation${lineAssocs.length > 1 ? 's' : ''} in ${lineObj.label}:</b>` +
        lineAssocs.map(a => {
          const wRow = findWgsRow(a.line, a.kind, a.mutId);
          return wRow ? formatMutTooltipBlock(wRow, a.r2) : `<div>• ${a.gene || a.mutId} (r²=${formatR2(a.r2)})</div>`;
        }).join('') + `</div>`;
    } else if (anyAssocs.length > 0) {
      assocHtml = `<div class="tt-assoc">Linked in other lines: ${anyAssocs.length} association(s)</div>`;
    }

    showTooltipHtml(
      `<div class="tt-title"><span class="swatch-box" style="background:${color}"></span>${kind === 'phage' ? 'Phage' : 'Host'} Barcode · ${lineObj.label}</div>` +
      `<div class="tt-mono">${bc}</div>` +
      (extraLine ? `<div>${extraLine}</div>` : '') +
      assocHtml,
      evt
    );
    document.getElementById('hover-status').innerHTML =
      `Hovering ${kind} barcode <b style="font-family:monospace">${bc}</b> (${lineObj.label})` +
      (lineAssocs.length ? ` — linked to <b>${lineAssocs.map(a => a.gene || a.mutId).join(', ')}</b>` : '');
  });

  slot.el.addEventListener('mouseleave', () => {
    hoveredBarcode = null;
    hideTooltip();
    updateAllOverlays();
    resetStatusBar();
  });

  slot.el.addEventListener('click', evt => {
    const [cx, cy] = localXY(evt, slot.el, slot.W, slot.H);
    const idx = hitCanvasIndex(slot.hitCanvas, cx, cy);
    if (idx === 0) {
      selectedBarcode = null;
      document.getElementById('bc-search-input').value = '';
      updateAllOverlays();
      resetStatusBar();
      return;
    }
    const lineObj = colState[lineKey]?.lineObj;
    if (!lineObj) return;
    let bc = null;
    if (mode === 'muller') bc = lineObj[slotKey].layers[idx - 1]?.bc;
    else if (mode === 'freq') bc = lineObj[slotKey].series[idx - 1]?.bc;
    else if (mode === 'lysis') bc = lineObj.hostLysis.series[idx - 1]?.bc;
    if (bc) selectBarcode(bc, kind, lineKey);
  });
}

function selectBarcode(bc, kind, sourceLine = null) {
  selectedBarcode = { bc, kind };
  document.getElementById('bc-search-input').value = `${kind}:${bc}`;

  const lineAssocs = sourceLine ? (lineBcToAssocs.get(`${sourceLine}||${kind}||${bc}`) || []) : [];
  const allAssocs = bcToAssocs.get(`${kind}||${bc}`) || [];
  const candidates = (lineAssocs.length > 0 ? lineAssocs : allAssocs).slice().sort((a, b) => {
    const ra = typeof a.r2 === 'number' ? a.r2 : -1;
    const rb = typeof b.r2 === 'number' ? b.r2 : -1;
    return rb - ra;
  });

  let openedSidebar = false;
  if (candidates.length > 0) {
    const siblings = candidates
      .map(a => ({ assoc: a, row: findWgsRow(a.line, a.kind, a.mutId) }))
      .filter(x => x.row !== null);
    if (siblings.length > 0) {
      const first = siblings[0];
      selectedMut = { mutId: first.assoc.mutId, kind: first.assoc.kind, sourceLine: first.assoc.line, row: first.row };
      openDetailsSidebar(first.assoc.line, first.assoc.kind, first.row, siblings.length > 1 ? siblings : null);
      openedSidebar = true;
    }
  }

  if (!openedSidebar) {
    closeDetailsSidebar(true);
  } else {
    updateAllOverlays();
  }
  resetStatusBar();
}

// ============================================================================
// Event Binding: WGS (Phage & Host)
// ============================================================================
function bindWgsSlotEvents(slot, lineKey, kind) {
  slot.el.addEventListener('mousemove', evt => {
    const [cx, cy] = localXY(evt, slot.el, slot.W, slot.H);
    const idx = hitCanvasIndex(slot.hitCanvas, cx, cy);
    if (idx === 0) {
      if (hoveredMut) {
        hoveredMut = null;
        updateAllOverlays();
      }
      hideTooltip();
      resetStatusBar();
      return;
    }
    const row = slot.filteredRows[idx - 1];
    if (!row) return;

    if (!hoveredMut || hoveredMut.mutId !== row.mutId || hoveredMut.sourceLine !== lineKey) {
      hoveredMut = { mutId: row.mutId, kind, sourceLine: lineKey };
      updateAllOverlays();
    }

    const lineObj = colState[lineKey]?.lineObj;
    const color = getWgsRowColor(row);
    const lineAssocs = lineMutToAssocs.get(`${lineKey}||${row.mutId}`) || [];
    const aaText = (row.aa_ref_seq || row.aa_new_seq) ? ` (${row.aa_ref_seq}→${row.aa_new_seq})` : '';
    const vals = Object.values(row.freqs).filter(v => Number.isFinite(v));
    const maxF = vals.length ? Math.max(...vals) : 0;

    let assocHtml = '';
    if (lineAssocs.length > 0) {
      assocHtml = `<div class="tt-assoc"><b>Linked ${kind} barcode${lineAssocs.length > 1 ? 's' : ''} in ${lineObj.label}:</b><br>` +
        lineAssocs.map(a => `• <span class="tt-mono">${a.bc}</span> (r²=${formatR2(a.r2)})`).join('<br>') + `</div>`;
    }

    showTooltipHtml(
      `<div class="tt-title"><span class="swatch-box" style="background:${color}"></span>${row.gene_name || row.locus_tag || 'intergenic'} · ${lineObj.label}</div>` +
      `<div>${row.type}${aaText} · pos ${row.position.toLocaleString()} · peak <b>${formatFreq(maxF)}</b></div>` +
      (row.gene_product ? `<div style="color:#cbd5e1;font-size:9.5px">${row.gene_product}</div>` : '') +
      assocHtml,
      evt
    );
    document.getElementById('hover-status').innerHTML =
      `Hovering ${kind} mutation <b>${row.gene_name || row.mutId}</b> (${lineObj.label})` +
      (lineAssocs.length ? ` — linked to barcode <b style="font-family:monospace">${lineAssocs.map(a => a.bc).join(', ')}</b>` : '');
  });

  slot.el.addEventListener('mouseleave', () => {
    hoveredMut = null;
    hideTooltip();
    updateAllOverlays();
    resetStatusBar();
  });

  slot.el.addEventListener('click', evt => {
    const [cx, cy] = localXY(evt, slot.el, slot.W, slot.H);
    const idx = hitCanvasIndex(slot.hitCanvas, cx, cy);
    if (idx === 0) {
      closeDetailsSidebar(true);
      return;
    }
    const row = slot.filteredRows[idx - 1];
    if (!row) return;
    selectedMut = { mutId: row.mutId, kind, sourceLine: lineKey, row };
    openDetailsSidebar(lineKey, kind, row);
    updateAllOverlays();
    resetStatusBar();
  });
}

function openDetailsSidebar(lineKey, kind, row, linkedSiblings = null) {
  const card = document.getElementById('wgs-details-card');
  const titleEl = document.getElementById('wgs-card-title');
  const bodyEl = document.getElementById('wgs-card-body');
  const wasHidden = card.classList.contains('hidden');

  const lineObj = colState[lineKey]?.lineObj;
  titleEl.textContent = `${row.gene_name || 'Mutation'} (${lineObj ? lineObj.label : lineKey})`;

  const aaStr = (row.aa_ref_seq || row.aa_new_seq) ? `${row.aa_ref_seq} → ${row.aa_new_seq}` : '—';
  const mutAssocs = mutToAssocs.get(row.mutId) || [];

  const shared = [];
  for (const lo of visibleLines) {
    const wObj = kind === 'phage' ? lo.wgsPhage : lo.wgsHost;
    if (!wObj) continue;
    const match = wObj.rows.find(r => r.mutId === row.mutId);
    if (match) shared.push({ label: lo.label, key: lo.key, days: wObj.days, row: match });
  }

  let html = '';
  if (linkedSiblings && linkedSiblings.length > 1) {
    html += `<div class="sidebar-mut-switcher"><span class="switcher-label">Linked mutations for barcode (${linkedSiblings.length})</span>`;
    linkedSiblings.forEach((sib, i) => {
      const isActive = sib.assoc.mutId === row.mutId && sib.assoc.line === lineKey;
      const lbl = `${sib.row.gene_name || 'mut'} ${sib.row.position.toLocaleString()} (r²=${formatR2(sib.assoc.r2)})`;
      html += `<button class="switcher-btn${isActive ? ' active' : ''}" data-idx="${i}">${lbl}</button>`;
    });
    html += `</div>`;
  }

  html += `
    <div class="det-row"><span class="det-k">mutId</span><span class="det-v">${row.mutId}</span></div>
    <div class="det-row"><span class="det-k">Contig</span><span class="det-v">${row.seq_id}</span></div>
    <div class="det-row"><span class="det-k">Position</span><span class="det-v">${row.position.toLocaleString()}</span></div>
    <div class="det-row"><span class="det-k">Type</span><span class="det-v">${row.type}${row.size ? ` (size ${row.size})` : ''}</span></div>
    <div class="det-row"><span class="det-k">Category</span><span class="det-v">${row.mutation_category || '—'}</span></div>
    <div class="det-row"><span class="det-k">AA change</span><span class="det-v">${aaStr}</span></div>
    <div class="det-row"><span class="det-k">Gene</span><span class="det-v">${row.gene_name || '—'}</span></div>
    <div class="det-row"><span class="det-k">Locus tag</span><span class="det-v">${row.locus_tag || '—'}</span></div>
    <div class="det-row"><span class="det-k">Product</span><span class="det-v prose">${row.gene_product || '—'}</span></div>
    <div class="det-row"><span class="det-k">Homologous</span><span class="det-v">${row.in_homologous_segment || 'False'}</span></div>
  `;

  if (mutAssocs.length > 0) {
    html += `<div class="det-section-title">Linked Barcodes (${mutAssocs.length})</div>`;
    for (const a of mutAssocs) {
      html += `
        <div class="assoc-card">
          <div><b>${a.line.replace('Line', 'Line ')}</b> · r² = <b>${formatR2(a.r2)}</b></div>
          <div class="assoc-bc" data-kind="${a.kind}" data-line="${a.line}" data-bc="${a.bc}" title="Click to pin barcode">${a.bc}</div>
        </div>
      `;
    }
  }

  html += `<div class="det-section-title">Allele Frequencies (${shared.length} line${shared.length === 1 ? '' : 's'})</div>`;
  for (const s of shared) {
    const allDays = [0, ...s.days];
    html += `<div style="font-weight:700;font-size:10px;margin-top:5px;">${s.label}</div>`;
    html += `<div class="det-freq-table-wrap"><table class="det-freq-table"><tr>` + allDays.map(d => `<th>D${d}</th>`).join('') + `</tr>`;
    html += `<tr>` + allDays.map(d => `<td>${formatFreq(s.row.freqs[String(d)])}</td>`).join('') + `</tr></table></div>`;
  }

  bodyEl.innerHTML = html;
  if (linkedSiblings && linkedSiblings.length > 1) {
    bodyEl.querySelectorAll('.switcher-btn').forEach(btn => {
      btn.addEventListener('click', () => {
        const sib = linkedSiblings[Number(btn.dataset.idx)];
        selectedMut = { mutId: sib.assoc.mutId, kind: sib.assoc.kind, sourceLine: sib.assoc.line, row: sib.row };
        openDetailsSidebar(sib.assoc.line, sib.assoc.kind, sib.row, linkedSiblings);
        updateAllOverlays();
        resetStatusBar();
      });
    });
  }
  bodyEl.querySelectorAll('.assoc-bc').forEach(el => {
    el.addEventListener('click', () => selectBarcode(el.dataset.bc, el.dataset.kind, el.dataset.line));
  });

  card.classList.remove('hidden');

  if (wasHidden) {
    requestAnimationFrame(() => renderAllColumns());
  }
}

function closeDetailsSidebar(rerender) {
  const card = document.getElementById('wgs-details-card');
  const wasOpen = !card.classList.contains('hidden');
  selectedMut = null;
  card.classList.add('hidden');
  if (wasOpen && rerender) {
    requestAnimationFrame(() => renderAllColumns());
  } else {
    updateAllOverlays();
  }
  resetStatusBar();
}

// ============================================================================
// Cross-Highlighting SVG Overlays (Bidirectional Mutation <-> Barcode)
// ============================================================================
function svgEl(tag, attrs) {
  const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
  return el;
}

function updateAllOverlays() {
  const linkedBarcodes = { host: new Map(), phage: new Map() };
  const linkedMuts = { host: new Map(), phage: new Map() };

  const addLinkedBc = (kind, lineKey, bc) => {
    const m = linkedBarcodes[kind];
    if (!m.has(lineKey)) m.set(lineKey, new Set());
    m.get(lineKey).add(bc);
  };
  const addLinkedMut = (kind, lineKey, mutId) => {
    const m = linkedMuts[kind];
    if (!m.has(lineKey)) m.set(lineKey, new Set());
    m.get(lineKey).add(mutId);
  };

  for (const mState of [selectedMut, hoveredMut]) {
    if (!mState) continue;
    const allA = mutToAssocs.get(mState.mutId) || [];
    for (const a of allA) addLinkedBc(a.kind, a.line, a.bc);
  }

  for (const bState of [selectedBarcode, hoveredBarcode]) {
    if (!bState) continue;
    const allA = bcToAssocs.get(`${bState.kind}||${bState.bc}`) || [];
    for (const a of allA) addLinkedMut(a.kind, a.line, a.mutId);
  }

  const allOverlaySlots = [
    'phageMuller', 'phagePelletMuller',
    'hostMuller', 'hostLysateMuller',
    'phageFreq', 'hostFreq',
    'hostLysis', 'wgsPhage', 'wgsHost',
  ];

  for (const lineObj of visibleLines) {
    const lKey = lineObj.key;
    const st = colState[lKey];
    if (!st) continue;

    for (const sk of allOverlaySlots) {
      if (st[sk] && st[sk].svg) st[sk].svg.innerHTML = '';
    }

    const drawBcSet = (kind, bc, color, lw, halo) => {
      if (kind === 'phage') {
        drawMullerHighlight(st.phageMuller, lineObj.phageMuller, bc, color, lw);
        drawMullerHighlight(st.phagePelletMuller, lineObj.phagePelletMuller, bc, color, lw);
        drawFreqHighlight(st.phageFreq, lineObj.phageFreq, bc, color, lw, halo);
      } else {
        drawMullerHighlight(st.hostMuller, lineObj.hostMuller, bc, color, lw);
        drawMullerHighlight(st.hostLysateMuller, lineObj.hostLysateMuller, bc, color, lw);
        drawFreqHighlight(st.hostFreq, lineObj.hostFreq, bc, color, lw, halo);
        drawLysisHighlight(st.hostLysis, lineObj.hostLysis, bc, color, lw, halo);
      }
    };

    if (selectedBarcode) {
      drawBcSet(selectedBarcode.kind, selectedBarcode.bc, '#2980b9', 2.2, true);
    }
    for (const kind of ['phage', 'host']) {
      const lset = linkedBarcodes[kind].get(lKey);
      if (lset) {
        for (const bc of lset) drawBcSet(kind, bc, '#d946ef', 2.3, true);
      }
    }
    if (hoveredBarcode) {
      drawBcSet(hoveredBarcode.kind, hoveredBarcode.bc, '#f39c12', 2.4, true);
    }

    if (selectedMut) {
      const slot = selectedMut.kind === 'phage' ? st.wgsPhage : st.wgsHost;
      const wObj = selectedMut.kind === 'phage' ? lineObj.wgsPhage : lineObj.wgsHost;
      drawWgsHighlight(slot, wObj, selectedMut.mutId, '#2980b9', 2.4);
    }
    for (const kind of ['phage', 'host']) {
      const mset = linkedMuts[kind].get(lKey);
      if (mset) {
        const slot = kind === 'phage' ? st.wgsPhage : st.wgsHost;
        const wObj = kind === 'phage' ? lineObj.wgsPhage : lineObj.wgsHost;
        for (const mid of mset) drawWgsHighlight(slot, wObj, mid, '#d946ef', 2.5);
      }
    }
    if (hoveredMut) {
      const slot = hoveredMut.kind === 'phage' ? st.wgsPhage : st.wgsHost;
      const wObj = hoveredMut.kind === 'phage' ? lineObj.wgsPhage : lineObj.wgsHost;
      drawWgsHighlight(slot, wObj, hoveredMut.mutId, '#f39c12', 2.6);
    }
  }
}

function drawMullerHighlight(slot, mData, bc, color, lw) {
  if (!slot || slot.placeholder || !slot.svg || !slot.xScale || !mData) return;
  if (collapsedRows.has(slot.el.dataset.rowKey)) return;
  const lay = mData.layers.find(l => l.bc === bc);
  if (!lay || mData.days.length < 2) return;
  const pts = [];
  for (let i = 0; i < mData.days.length; i++) {
    pts.push(`${slot.xScale(mData.days[i]).toFixed(1)},${slot.yScale(Math.min(1, lay.y1[i])).toFixed(1)}`);
  }
  for (let i = mData.days.length - 1; i >= 0; i--) {
    pts.push(`${slot.xScale(mData.days[i]).toFixed(1)},${slot.yScale(Math.min(1, lay.y0[i])).toFixed(1)}`);
  }
  slot.svg.appendChild(svgEl('polygon', {
    points: pts.join(' '),
    fill: color,
    'fill-opacity': '0.28',
    stroke: color,
    'stroke-width': lw,
  }));
}

function drawFreqHighlight(slot, fData, bc, color, lw, halo) {
  if (!slot || slot.placeholder || !slot.svg || !slot.xScale || !fData) return;
  if (collapsedRows.has(slot.el.dataset.rowKey)) return;
  const s = fData.series.find(x => x.bc === bc);
  if (!s) return;
  const pts = [];
  for (let i = 0; i < fData.days.length; i++) {
    const v = s.ys[i];
    if (v !== null && v !== undefined && Number.isFinite(v)) {
      pts.push([slot.xScale(fData.days[i]), slot.yScale(logit(v))]);
    }
  }
  if (pts.length === 0) return;
  const dAttr = pts.map(([x, y], i) => `${i === 0 ? 'M' : 'L'}${x.toFixed(1)},${y.toFixed(1)}`).join('');
  if (halo) {
    slot.svg.appendChild(svgEl('path', { d: dAttr, fill: 'none', stroke: '#ffffff', 'stroke-width': lw + 2, 'stroke-linejoin': 'round' }));
  }
  slot.svg.appendChild(svgEl('path', { d: dAttr, fill: 'none', stroke: color, 'stroke-width': lw, 'stroke-linejoin': 'round' }));
  for (const [x, y] of pts) {
    slot.svg.appendChild(svgEl('circle', { cx: x.toFixed(1), cy: y.toFixed(1), r: 2.0, fill: color, stroke: '#fff', 'stroke-width': 0.5 }));
  }
}

function drawLysisHighlight(slot, lData, bc, color, lw, halo) {
  if (!slot || slot.placeholder || !slot.svg || !slot.xScale || !lData) return;
  if (collapsedRows.has(slot.el.dataset.rowKey)) return;
  const s = lData.series.find(x => x.bc === bc);
  if (!s) return;
  const segs = [];
  let cur = [];
  for (let i = 0; i < lData.days.length; i++) {
    const v = s.ys[i];
    if (v !== null && v !== undefined && Number.isFinite(v)) {
      const yc = Math.max(-4, Math.min(4, v));
      cur.push([slot.xScale(lData.days[i]), slot.yScale(yc)]);
    } else if (cur.length > 0) {
      segs.push(cur);
      cur = [];
    }
  }
  if (cur.length > 0) segs.push(cur);
  for (const seg of segs) {
    if (seg.length === 0) continue;
    const dAttr = seg.map(([x, y], i) => `${i === 0 ? 'M' : 'L'}${x.toFixed(1)},${y.toFixed(1)}`).join('');
    if (seg.length > 1) {
      if (halo) {
        slot.svg.appendChild(svgEl('path', { d: dAttr, fill: 'none', stroke: '#ffffff', 'stroke-width': lw + 2, 'stroke-linejoin': 'round' }));
      }
      slot.svg.appendChild(svgEl('path', { d: dAttr, fill: 'none', stroke: color, 'stroke-width': lw, 'stroke-linejoin': 'round' }));
    }
    for (const [x, y] of seg) {
      slot.svg.appendChild(svgEl('circle', { cx: x.toFixed(1), cy: y.toFixed(1), r: 2.0, fill: color, stroke: '#fff', 'stroke-width': 0.5 }));
    }
  }
}

function drawWgsHighlight(slot, wObj, mutId, color, lw) {
  if (!slot || slot.placeholder || !slot.svg || !slot.xScale || !wObj) return;
  if (collapsedRows.has(slot.el.dataset.rowKey)) return;
  const row = slot.filteredRows.find(r => r.mutId === mutId);
  if (!row) return;
  const allDays = [0, ...wObj.days];
  const pts = [];
  for (const d of allDays) {
    const v = row.freqs[String(d)];
    if (v !== undefined && v !== null && Number.isFinite(v)) {
      pts.push([slot.xScale(d), slot.yScale(v)]);
    }
  }
  if (pts.length === 0) return;
  const dAttr = pts.map(([x, y], i) => `${i === 0 ? 'M' : 'L'}${x.toFixed(1)},${y.toFixed(1)}`).join('');
  slot.svg.appendChild(svgEl('path', { d: dAttr, fill: 'none', stroke: '#ffffff', 'stroke-width': lw + 2.2, 'stroke-linejoin': 'round' }));
  slot.svg.appendChild(svgEl('path', { d: dAttr, fill: 'none', stroke: color, 'stroke-width': lw, 'stroke-linejoin': 'round' }));
  for (const [x, y] of pts) {
    slot.svg.appendChild(svgEl('circle', { cx: x.toFixed(1), cy: y.toFixed(1), r: 2.8, fill: color, stroke: '#fff', 'stroke-width': 0.8 }));
  }
}

// Start
init();
