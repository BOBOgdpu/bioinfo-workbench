'use strict';

function senClinicalFigures(d) {
  const panels = [];
  const width = 1120;
  const ink = '#182F43', muted = '#4D6476', grid = '#D8E2E9';
  const blue = '#256698', red = '#BD4546', teal = '#107D73';
  const valid = Number.isFinite;
  const number = x => String(+x.toPrecision(4)).replace(/^-/,'−');
  const label = {age:'Age (years)',grade:'Grade',sex:'Sex'};
  const valueLabel = (name,v) => name==='sex' ? ['Female','Male'][v] : number(v);
  let ctx;

  function text(value,x,y,size=23,color=ink,align='center',bold=false,limit=1040) {
    ctx.fillStyle = color;
    ctx.font = (bold ? 'bold ' : '')+size+'px Arial, sans-serif';
    ctx.textAlign = align;
    ctx.fillText(String(value),x,y,limit);
  }

  function line(x1,y1,x2,y2,color=grid,weight=1.5) {
    ctx.strokeStyle = color;
    ctx.lineWidth = weight;
    ctx.beginPath();
    ctx.moveTo(x1,y1);
    ctx.lineTo(x2,y2);
    ctx.stroke();
  }

  function dot(x,y,r,color) {
    ctx.fillStyle = color;
    ctx.beginPath();
    ctx.arc(x,y,r,0,Math.PI*2);
    ctx.fill();
  }

  function panel(name,height,titleZh,titleEn,zh,en) {
    const canvas = document.createElement('canvas');
    canvas.width = width*1.6;
    canvas.height = Math.ceil(height*1.6);
    canvas.setAttribute('aria-label',titleEn);
    ctx = figureContext(canvas);
    ctx.setTransform(1.6,0,0,1.6,0,0);
    ctx.fillStyle = '#FFFFFF';
    ctx.fillRect(0,0,width,height);
    text(titleEn,width/2,53,35,ink,'center',true);
    panels.push({name:'sen-'+name,canvas,titleZh,titleEn,zh,en});
  }

  function riskByTrait() {
    const scores = d.model?.scores;
    if (!scores?.length || !scores.every(valid)) return;
    const traits = Object.keys(label).filter(name=>{
      const values = d.clinical?.[name];
      return values?.length===scores.length && values.every(valid) && new Set(values).size>1;
    });
    if (!traits.length) return;
    const age = traits.includes('age');
    const categorical = traits.some(name=>name!=='age');
    panel('risk-clinical',709,'临床特征与折外风险评分','Clinical features and out-of-fold risk',
      '每个点代表一名患者的折外基因风险评分。颜色按对应训练折的中位数分组。'+
        (age ? '年龄按连续变量展示。' : '')+
        (categorical ? '分类变量的散点沿水平方向错开，黑线标示各类别中位数。' : ''),
      'Each point shows one patient’s held-out expression score. Colors use training-fold median cutoffs. '+
        (age ? 'Age is displayed continuously. ' : '')+
        (categorical ? 'For categorical features, horizontal jitter separates points and dark bars mark medians.' : ''));
    for (const [i,name] of ['Low risk','High risk'].entries()) {
      dot(374+222*i,100,8,i ? red : blue);
      text(name,395+222*i,108,23,ink,'left');
    }
    const top = 151, bottom = 568, left = 137, right = 1081;
    const min = Math.min(...scores,0), max = Math.max(...scores,0);
    const raw = (max-min || 1)/5;
    const base = 10**Math.floor(Math.log10(raw));
    const step = [1,2,2.5,5,10].find(v=>v*base>=raw)*base;
    const lo = Math.floor(min/step), hi = Math.max(lo+1,Math.ceil(max/step));
    const y = v => bottom-(bottom-top)*(v/step-lo)/(hi-lo);
    for (let i=lo;i<=hi;i++) {
      const row = y(i*step);
      line(left,row,right,row,i===0 ? '#9EB1BF' : grid);
      text(number(i*step),left-18,row+8,22,muted,'right',false,66);
    }
    ctx.save();
    ctx.translate(42,(top+bottom)/2);
    ctx.rotate(-Math.PI/2);
    text('Standardized risk score',0,0,25);
    ctx.restore();
    const slot = (right-left)/traits.length;
    for (const [index,name] of traits.entries()) {
      const values = d.clinical[name];
      const start = left+index*slot;
      const levels = [...new Set(values)].sort((a,b)=>a-b);
      const continuous = name==='age';
      const x = continuous
        ? v=>start+44+(slot-88)*(v-levels[0])/(levels.at(-1)-levels[0])
        : v=>start+slot*(levels.indexOf(v)+.5)/levels.length;
      const ticks = continuous ? [levels[0],(levels[0]+levels.at(-1))/2,levels.at(-1)] : levels;
      line(start,top,start,bottom,index===0 ? muted : grid,2);
      line(start+4,bottom,start+slot-4,bottom,muted,2);
      text(label[name],start+slot/2,666,25,ink,'center',true);
      ticks.forEach(v=>text(valueLabel(name,v),x(v),614,22,muted,'center',false,slot/ticks.length-9));
      const radius = scores.length>400 ? 4 : 5.5;
      const spread = continuous ? 0 : Math.min(42,.33*slot/levels.length);
      ctx.globalAlpha = .67;
      values.forEach((v,i)=>{
        const offset = spread*(2*((i*.61803398875)%1)-1);
        dot(x(v)+offset,y(scores[i]),radius,d.model.high[i] ? red : blue);
      });
      ctx.globalAlpha = 1;
      if (continuous) continue;
      for (const v of levels) {
        const group = scores.filter((_,i)=>values[i]===v).sort((a,b)=>a-b);
        const median = (group[Math.floor((group.length-1)/2)]+group[Math.floor(group.length/2)])/2;
        line(x(v)-spread,y(median),x(v)+spread,y(median),ink,5);
      }
    }
  }

  function nomogram() {
    const fit = d.model?.clinical?.combined;
    if (!fit?.weights?.length || !fit.horizons?.length) return;
    const expression = fit.weights.filter(w=>w.source==='expression');
    const clinical = fit.weights.filter(w=>w.source==='clinical');
    if (!expression.length || !clinical.length) return;

    // Derive ranges in centered LP units, with the original sample order.
    // A negative coefficient reverses the printed scale of that variable.
    const n = d.model.scores.length;
    const expressionLP = new Float64Array(n);
    for (const w of expression) {
      const values = d.expressionByGene?.get(w.gene);
      if (values?.length!==n || !values.every(valid)) return;
      for (let i=0;i<n;i++) expressionLP[i] += (values[i]-w.mean)*w.coefficient;
    }
    const axes = [];
    function addAxis(name,values,coefficient,mean) {
      const min = Math.min(...values), max = Math.max(...values);
      const levels = name==='sex' || name==='grade'
        ? [...new Set(values)].sort((a,b)=>a-b)
        : Array.from({length:6},(_,i)=>min+(max-min)*i/5);
      if (coefficient<0) levels.reverse();
      const lp = v => (v-mean)*coefficient;
      const lower = lp(levels[0]), span = lp(levels.at(-1))-lower;
      axes.push({name,levels,lp,lower,span});
    }
    addAxis('expression',expressionLP,1,0);
    for (const w of clinical) {
      const values = d.clinical[w.gene];
      if (values?.length!==n || !values.every(valid)) return;
      addAxis(w.gene,values,w.coefficient,w.mean);
    }
    if (axes.some(a=>!(a.span>0) || !valid(a.span))) return;
    const lower = axes.reduce((v,a)=>v+a.lower,0);
    const span = axes.reduce((v,a)=>v+a.span,0);
    const targets = fit.horizons.map(({time})=>{
      const baseline = fit.baseline.findLast(b=>b.time<=time);
      return {time,hazard:baseline?.hazard};
    }).filter(t=>valid(t.hazard) && t.hazard>0);
    if (!targets.length) return;

    // Each component has its own point scale. Their maxima add to 100.
    // Only the total-points and survival axes share horizontal coordinates.
    const total = 195+axes.length*107;
    const formula = 'LP = '+number(lower)+' + '+number(span/100)+' × P';
    panel('nomogram',total+targets.length*92+93,'临床联合模型列线图','Combined Cox survival nomogram',
      '列线图基于全队列重拟合的联合 Cox 模型。表达分量 E = Σ βⱼ(xⱼ − μⱼ)/σⱼ，使用联合模型中各基因的标准化系数、均值和标准差。'+
        '在各轴下方找到输入值，读取上方分数并相加得到 P。从总分轴垂直向下读取生存率。'+
        '线性预测值近似为 '+formula+'，生存率 S(t) = exp[−H₀(t)exp(LP)]，H₀(t) 为 Breslow 累积基线风险。',
      'Full-cohort combined Cox refit. Expression component E = Σ βⱼ(xⱼ − μⱼ)/σⱼ uses the combined model’s standardized gene coefficients, means and SDs. '+
        'Read each input below its axis and sum the corresponding points above it to obtain P. Project the total vertically to the survival scales. '+
        'With rounded constants, '+formula+'. Survival is S(t) = exp[−H₀(t)exp(LP)] using the Breslow cumulative baseline hazard.');
    text('Full-cohort refit    ·    Read values below each scale and add the points above',width/2,96,23,muted);
    const left = 263, right = 1054, widthAxis = right-left;
    const x = percent => left+widthAxis*percent/100;
    axes.forEach((a,i)=>{
      const y = 172+107*i;
      const name = a.name==='expression' ? 'Expression LP' : label[a.name] || a.name;
      text(name,38,y+8,24,ink,'left',true,201);
      line(left,y,right,y,muted,2);
      const continuous = a.name==='age' || a.name==='expression';
      if (continuous) for (let j=1;j<25;j++) line(x(j*4),y-4,x(j*4),y+4,muted,1);
      for (const v of a.levels) {
        const delta = a.lp(v)-a.lower;
        const at = x(100*delta/a.span);
        line(at,y-10,at,y+10,ink,2);
        text(number(100*delta/span),at,y-20,22,teal,'center',true,122);
        text(valueLabel(a.name,v),at,y+36,22,ink,'center',false,120);
      }
    });
    line(38,total-61,1080,total-61,grid,2);
    text('Total points',38,total+8,25,teal,'left',true);
    line(left,total,right,total,teal,3);
    for (let p=0;p<=100;p+=2) {
      const at = x(p);
      if (p%10===0) {
        line(at,total,at,total+targets.length*92,grid);
        text(p,at,total-20,22,teal,'center',true);
      }
      line(at,total-(p%10===0 ? 11 : 5),at,total+4,teal,2);
    }
    targets.forEach(({time,hazard},i)=>{
      const y = total+(i+1)*92;
      text(number(time)+' mo survival',38,y+8,23,ink,'left',true,203);
      line(left,y,right,y,muted,2);
      // Invert S(t|LP) to place nonuniform probability ticks exactly.
      const marks = [.999,.995,.99,.98,.95,.9,.8,.7,.6,.5,.4,.3,.2,.1,.05,.02,.01,.005,.001]
        .map(s=>({s,at:x(100*(Math.log(-Math.log(s)/hazard)-lower)/span)}))
        .filter(m=>m.at>=left && m.at<=right);
      // Very narrow LP ranges can fall between conventional percentiles.
      if (marks.length<3) {
        marks.length = 0;
        for (let p=0;p<=100;p+=20) {
          marks.push({at:x(p),s:Math.exp(-hazard*Math.exp(lower+span*p/100))});
        }
      }
      let previous = -Infinity;
      for (const {s,at} of marks) {
        const show = at-previous>72;
        line(at,y-5,at,y+(show ? 10 : 5),muted,2);
        if (!show) continue;
        const value = s<.001 ? '<0.1' : s>.999 ? '>99.9' : String(+(100*s).toFixed(1));
        text(value+'%',at,y+38,21,ink,'center',false,68);
        previous = at;
      }
    });
  }

  function response() {
    if (!d.response) return;
    const {a,b,p} = d.response;
    if (!(a.n && b.n && valid(p))) return;
    panel('ici-response',494,'免疫检查点抑制剂治疗应答','Observed response to checkpoint blockade',
      '仅纳入有免疫检查点抑制剂治疗应答记录的患者。点和横线分别表示应答率及 Wilson 95% 置信区间，组间采用双侧 Fisher 精确检验。',
      'Among patients with recorded checkpoint inhibitor outcomes, points and bars show response proportions and Wilson 95% confidence intervals. The comparison uses a two-sided Fisher exact test.');
    text('Two-sided Fisher exact P '+(p<.001 ? '< 0.001' : '= '+number(p)),width/2,99,23,muted);
    const x = v=>231+588*v;
    text('Responders',1065,154,23,ink,'right',true);
    for (let i=0;i<=5;i++) {
      line(x(i/5),158,x(i/5),371);
      text(i*20+'%',x(i/5),406,22,muted);
    }
    [a,b].forEach(({hits,n},i)=>{
      const y = 211+105*i, color = i ? red : blue;
      const fraction = hits/n, z = 1.96;
      const denominator = 1+z*z/n;
      const center = (fraction+z*z/(2*n))/denominator;
      const half = z*Math.sqrt(fraction*(1-fraction)/n+z*z/(4*n*n))/denominator;
      text(d.labels[i],46,y+8,25,color,'left',true,147);
      line(x(center-half),y,x(center+half),y,color,4);
      for (const end of [center-half,center+half]) line(x(end),y-11,x(end),y+11,color,3);
      dot(x(fraction),y,10,color);
      text(hits+' / '+n+'  ('+(100*fraction).toFixed(1)+'%)',1065,y+8,23,ink,'right',false,207);
    });
    text('Response rate',x(.5),454,25);
  }

  riskByTrait();
  nomogram();
  response();
  return panels;
}
