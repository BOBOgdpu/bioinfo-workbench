'use strict';

{
  const buttons = [...document.querySelectorAll('[data-example]')];

  function translateQuickStart() {
    $('quickTitle').textContent = lng('内置示例', 'Included datasets');
    $('quickHint').textContent = lng(
      '载入数据后，核对样本分组和比较方向，再运行差异分析。',
      'After loading a dataset, review sample groups and contrast direction before running differential expression.'
    );
  }

  $('language').addEventListener('click', translateQuickStart);
  translateQuickStart();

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
      } finally {
        for (const control of buttons) control.disabled = false;
      }
    });
  }
}
