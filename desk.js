// Keep the analysis controls in their original forms. Shortcuts navigate the
// existing panels so they also work after a dataset or language change.
(() => {
  'use strict';
  const root = document.documentElement;
  const byId = id => document.getElementById(id);
  const left = document.querySelector('.workspace-controls');
  const right = document.querySelector('.workspace-output');
  const desktop = matchMedia('(min-width: 991px) and (min-height: 600px)');
  const english = () => root.lang.startsWith('en');
  const embedded = root.classList.contains('embedded-workspace');
  if (!left || !right) return;

  const palette = byId('paperStyle');
  if (palette && byId('language')) {
    const names = new Map([
      ['原始配色','Original'], ['晴海桃雾','Sea & peach'], ['青柠鸢尾','Lime & iris'],
      ['雾蓝赤陶','Blue & clay'], ['杏露松影','Apricot & pine'], ['莓雪浅湾','Berry & teal'],
      ['青瓷麦金','Celadon & gold']
    ]);
    function translateColors() {
      const select = palette.querySelector('select');
      if (!select) return;
      const text = english() ? 'Palette' : '全稿配色';
      if (palette.firstChild.nodeType === Node.TEXT_NODE) palette.firstChild.data = text;
      select.setAttribute('aria-label', text);
      for (const option of select.options) {
        if (names.has(option.value)) option.textContent = english() ? names.get(option.value) : option.value;
      }
    }
    translateColors();
    new MutationObserver(translateColors).observe(root, {attributes:true, attributeFilter:['lang']});
  }

  if (embedded) {
    // The parent and personal workspace share the layout theme, not result state.
    if (parent.location.origin === location.origin) {
      const host = parent.document.documentElement;
      const sync = () => {root.dataset.theme = host.dataset.theme || 'indigo';};
      sync();
      new MutationObserver(sync).observe(host, {attributes:true, attributeFilter:['data-theme']});
    }
    byId('outputNav').addEventListener('click', event => {
      if (event.target.closest('button[data-view]') && !byId('moduleGroups').hidden) {
        byId('toggleModules').click();
        requestAnimationFrame(() => window.scrollTo(0,0));
      }
    });
    return;
  }

  const bulk = root.classList.contains('research-document');
  const spatial = Boolean(byId('runForm'));
  if (!bulk && !byId('inputs')) return;
  const jumpBar = document.createElement('div');
  jumpBar.className = 'desk-jump';
  jumpBar.setAttribute('role','group');
  left.prepend(jumpBar);

  const items = bulk ? [
    ['导入', 'Import', '#data'],
    ['方案', 'Plans', '#researchPlanner'],
    ['参数', 'Settings', '#toxOptions, #senOptions, #rpDataSettings, #rpEvidence, .layout-picker, #rpProtocolDetails'],
    ['运行', 'Run', '#rpActions, #rpProgress.active'],
    ['下载', 'Files', '#researchWordZh:not(:empty), #researchWord:not(:empty), #researchDownload:not(:empty)'],
    ['流程', 'Track', '#workflow']
  ] : spatial ? [
    ['数据导入','Import','#inputs'], ['研究方案','Plans','#plans'],
    ['参数与运行','Run','#runForm'], ['手稿下载','Files','#manuscript']
  ] : [
    ['数据导入','Import','#inputs'], ['公开队列','Studies','#moreStudies'],
    ['研究方案','Plans','#plans'], ['统计结果','Findings','#summaryCard']
  ];
  let selected;
  const entries = items.map(([zh,en,selector]) => {
    const button = document.createElement('button');
    button.type = 'button';
    jumpBar.append(button);
    const target = () => [...left.querySelectorAll(selector)].find(e => e.getClientRects().length);
    button.addEventListener('click', () => {
      const destination = target();
      if (!destination) return;
      if (destination instanceof HTMLDetailsElement) destination.open = true;
      left.scrollTop += destination.getBoundingClientRect().top - jumpBar.getBoundingClientRect().bottom - 12;
      selected = {button, position:left.scrollTop};
      if (destination.id === 'rpActions' && byId('rpRun').disabled && !byId('confirmGroups').checked) {
        byId('confirmGroups').scrollIntoView({block:'nearest'});
      }
      highlight(button);
    });
    return {button, target, zh, en};
  });

  function highlight(active) {
    for (const {button} of entries) {
      if (button === active) button.setAttribute('aria-current','location');
      else button.removeAttribute('aria-current');
    }
  }
  function refresh() {
    if (!desktop.matches) return;
    let active;
    const top = jumpBar.getBoundingClientRect().bottom + 28;
    for (const {target,button} of entries) {
      const element = target();
      button.disabled = !element;
      if (element && (element.getBoundingClientRect().top <= top || !active)) active = button;
    }
    if (selected && (selected.position !== left.scrollTop || selected.button.disabled)) selected = null;
    highlight(selected?.button || active);
  }
  function language() {
    jumpBar.setAttribute('aria-label', english() ? 'Jump to section' : '定位到操作步骤');
    for (const {button,zh,en} of entries) button.textContent = english() ? en : zh;
  }
  language();
  byId('language')?.addEventListener('click', language);
  let frame;
  function schedule() {
    if (!frame) frame = requestAnimationFrame(() => {frame = 0; refresh();});
  }
  left.addEventListener('scroll', schedule, {passive:true});
  const changes = new MutationObserver(schedule);
  changes.observe(left, {childList:true, subtree:true, attributes:true, attributeFilter:['hidden']});
  changes.observe(root, {attributes:true, attributeFilter:['class']});

  const method = bulk ? null : byId('method');
  const grid = document.querySelector('.workspace-grid');
  function layout() {
    root.classList.toggle('desk', desktop.matches);
    if (method) {
      if (desktop.matches) left.append(method);
      else grid.after(method);
    }
    if (bulk) {
      if (desktop.matches) byId('workspaceNotice').before(palette);
      else document.querySelector('.workspace-switch').before(palette);
    }
    schedule();
  }
  layout();
  desktop.addEventListener('change', layout);
  document.querySelector('a[href="#method"]')?.addEventListener('click', () => {
    if (method) method.open = true;
  });

  if (bulk) {
    const files = entries[4];
    document.querySelector('.topbar a[href="#manuscript"]')?.addEventListener('click', event => {
      if (root.classList.contains('show-personal') || !files.target()) return;
      event.preventDefault();
      event.stopImmediatePropagation();
      if (desktop.matches) files.button.click();
      else files.target().scrollIntoView({block:'start'});
    }, true);
    // Preserve the full step tooltip outside the independently scrolling pane.
    const catalog = byId('rpCatalog');
    function positionPreview() {
      if (!desktop.matches) return;
      const bounds = catalog.getBoundingClientRect();
      catalog.style.setProperty('--preview-left', bounds.left + 'px');
      catalog.style.setProperty('--preview-width', bounds.width + 'px');
      catalog.style.setProperty('--preview-top', bounds.bottom + 'px');
      catalog.style.setProperty('--preview-bottom', (innerHeight - bounds.top) + 'px');
    }
    catalog.addEventListener('mouseover', positionPreview);
    catalog.addEventListener('focusin', positionPreview);
    left.addEventListener('scroll', positionPreview, {passive:true});
    window.addEventListener('resize', positionPreview);
    document.addEventListener('workbenchdatachange', () => {
      if (!desktop.matches || root.classList.contains('show-personal')) return;
      requestAnimationFrame(() => {
        if (!byId('designFields').hidden) {
          right.scrollTop = 0;
          byId('researchPlanner').scrollIntoView({block:'start'});
        }
      });
    });
    byId('personalMode').addEventListener('click', () => {left.scrollTop = 0;});
    byId('researchMode').addEventListener('click', () => {right.scrollTop = 0;});
  } else {
    // Give the plot the available height even when the number of tabs,
    // condition selectors or title lines changes. Retain the source aspect ratio.
    const viewer = right.querySelector('.viewer');
    function measure() {
      if (!desktop.matches || !viewer.offsetHeight) return;
      const bottom = right.getBoundingClientRect().bottom;
      const y = viewer.querySelector('.plotbar').getBoundingClientRect().bottom + right.scrollTop;
      viewer.style.setProperty('--plot-height', Math.max(210, bottom - y - 23) + 'px');
    }
    const observer = new ResizeObserver(measure);
    for (const node of [right, byId('tabs'), byId('snapshot') || right.querySelector('.bar'), viewer.querySelector('.plotbar')]) {
      if (node) observer.observe(node);
    }
    byId('tabs').addEventListener('click', e => {
      if (desktop.matches && e.target.closest('button')) right.scrollTop = 0;
    });
    byId('plans').addEventListener('click', e => {
      if (desktop.matches && e.target.closest('button[data-plan]')) right.scrollTop = 0;
    });
    if (!spatial && !byId('expand')) {
      // Allow the full-resolution single-cell image to be reviewed on small screens.
      const zoom = document.createElement('button');
      zoom.type = 'button';
      zoom.textContent = '放大';
      byId('saveFig').after(zoom);
      zoom.addEventListener('click', () => {
        const source = viewer.querySelector('canvas:not([hidden]),img:not([hidden])');
        if (!source) return;
        const dialog = document.createElement('dialog');
        dialog.className = 'desk-preview';
        dialog.setAttribute('aria-label', byId('plotTitle').textContent);
        const close = document.createElement('button');
        close.type = 'button';
        close.textContent = '关闭';
        const copy = source.cloneNode(false);
        copy.removeAttribute('id');
        if (copy instanceof HTMLCanvasElement) copy.getContext('2d').drawImage(source,0,0);
        dialog.append(close, copy);
        dialog.addEventListener('click', event => {
          if (event.target !== copy) dialog.close();
        });
        dialog.addEventListener('close', () => dialog.remove());
        document.body.append(dialog);
        dialog.showModal();
      });
    }
    if (spatial) {
      byId('analyze').addEventListener('click', () => {
        if (desktop.matches) {
          right.scrollTop = 0;
          byId('status').scrollIntoView({block:'nearest'});
        }
      });
      const result = byId('results');
      new MutationObserver(() => {if (!result.hidden) right.scrollTop = 0;})
        .observe(result,{attributes:true, attributeFilter:['hidden']});
    }
  }
})();
