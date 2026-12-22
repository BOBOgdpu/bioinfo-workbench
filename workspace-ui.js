'use strict';

{
  const nav = $('outputNav');
  const groups = [
    {label:['比较与质控','Comparison & QC'], views:['charts','qc','expression']},
    {label:['通路与免疫','Pathways & immunity'], views:['enrichment','gsea','gsva','pathwayScores','immune']},
    {label:['网络与调控','Networks & regulation'], views:['network','ppi','tf','deletion']},
    {label:['验证与整理','Validation & reporting'], views:['prediction','genetics','venn','word','history']}
  ];

  const container = document.createElement('div');
  container.id = 'moduleGroups';
  nav.append(container);
  const toggle = $('toggleModules');
  function labelToggle() {
    toggle.textContent = container.hidden ? lng('展开', 'Expand') : lng('收起', 'Collapse');
    toggle.setAttribute('aria-expanded', String(!container.hidden));
  }
  toggle.onclick = () => {
    container.hidden = !container.hidden;
    labelToggle();
  };
  $('language').addEventListener('click', labelToggle);
  labelToggle();

  for (const {label,views} of groups) {
    const group = document.createElement('div');
    group.className = 'module-group';
    const title = document.createElement('span');
    title.className = 'module-label';
    group.append(title);
    const buttons = document.createElement('div');
    buttons.className = 'module-buttons';
    for (const view of views) {
      const button = nav.querySelector(`[data-view="${view}"]`);
      if (button) buttons.append(button);
    }
    group.append(buttons);
    container.append(group);
    title.textContent = lng(...label);
    $('language').addEventListener('click', () => { title.textContent = lng(...label); });
  }

  const links = document.querySelectorAll('.topbar nav a');
  function highlight(target) {
    for (const link of links) {
      if (link.hash === target) link.setAttribute('aria-current', 'location');
      else link.removeAttribute('aria-current');
    }
  }
  document.addEventListener('click', event => {
    const anchor = event.target.closest('a[href^="#"]');
    if (anchor) highlight(anchor.hash);
    const button = event.target.closest('[data-view]');
    if (button) highlight(button.dataset.view === 'word' ? '#manuscript' : '#results');
  });
  window.addEventListener('hashchange', () => highlight(location.hash || '#data'));
  if (location.hash) highlight(location.hash);
}
