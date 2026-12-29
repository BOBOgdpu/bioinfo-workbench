'use strict';
for (const file of ['sen-grid.js', 'sen-nonlinear.js', 'sen-special.js', 'sen-survival.js']) {
  importScripts(file + location.search);
}
self.onmessage = ({data}) => {
  try {
    const {matrix, time, event, names, clinical} = data;
    const report = progress => self.postMessage({progress});
    self.postMessage({model: senSurvival(matrix, time, event, names, clinical, report)});
  } catch (error) {
    self.postMessage({error: error.message});
  }
};
