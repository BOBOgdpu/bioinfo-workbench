'use strict';

{
  const buttons = [...document.querySelectorAll('[data-example]')];

  function showStartState() {
    const loaded = Boolean(state.matrix);
    $('startExample').hidden = loaded;
    $('reviewDesign').hidden = !loaded;
    $('startTitle').textContent = loaded ? lng('已载入 ', 'Loaded ') + state.source : lng('从两组比较开始', 'Start with a two-group comparison');
    $('startHint').textContent = loaded
      ? lng('核对比较方向并运行差异分析，即可查看结果。', 'Check the contrast and run differential expression to view results.')
      : lng('导入数据并确认分组后，在这里查看火山图、PCA 和热图。', 'Import data and confirm groups to view your volcano plot, PCA and heatmap here.');
    $('quickTitle').textContent = lng('示例数据', 'Examples');
  }

  $('language').addEventListener('click', showStartState);
  document.addEventListener('workbenchdatachange', () => {
    showStartState();
    selectView('charts');
    if(state.matrix && matchMedia('(max-width: 900px)').matches) {
      requestAnimationFrame(()=>$('design').scrollIntoView({block:'start'}));
    }
  });
  showStartState();

  for (const button of buttons) {
    button.addEventListener('click', async () => {
      if ($('demo').disabled) return;

      const code = button.dataset.example;
      const isGeo = code === 'geo';
      const status = isGeo ? 'geoStatus' : 'tcgaStatus';
      $(isGeo ? 'geoPanel' : 'tcgaPanel').open = true;
      for (const control of buttons) control.disabled = true;
      try {
        await action(isGeo ? 'demo' : 'tcgaDirectForm', status,
          isGeo ? demo : () => loadBundledTcga(code));
        if (button.id === 'startExample') {
          const destination = state.matrix ? 'design' : 'data';
          $(destination).scrollIntoView({block: 'start'});
        }
      } finally {
        for (const control of buttons) control.disabled = false;
      }
    });
  }
}
