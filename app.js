'use strict';

const $ = id => document.getElementById(id);
const lng = (zh,en) => document.documentElement.lang === 'en' ? en : zh;
const fmt = x => Math.abs(x) < .001 ? x.toExponential(2) : x.toFixed(3);
const size = n => n.toLocaleString();
const cells = text => text.trim().split(/\r?\n/).map(line => line.split('\t'));
const state = {};
const personalWorkspace = new URLSearchParams(location.search).get('workspace') === 'personal';

// Use the entry script's release for lazy-loaded analysis code and its cache manifest.
const releaseQuery = document.currentScript?.src ? new URL(document.currentScript.src).search : '';
const analysisEngine = () => bulkEngine();

const geoUrl = id => 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+id;
const papers = {
  xcell:"Aran D, Hu Z, Butte AJ. xCell: digitally portraying the tissue cellular heterogeneity landscape. Genome Biol. 2017;18:220. doi:10.1186/s13059-017-1349-1.",
  collectri:"Müller-Dott S, Tsirvouli E, Vazquez M, et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. Nucleic Acids Res. 2023;51:10934–10949. doi:10.1093/nar/gkad841.",
  tide:"Jiang P, Gu S, Pan D, et al. Signatures of T cell dysfunction and exclusion predict cancer immunotherapy response. Nat Med. 2018;24:1550–1558. doi:10.1038/s41591-018-0136-1.",
  cmap:"Subramanian A, Narayan R, Corsello SM, et al. A Next Generation Connectivity Map: L1000 Platform and the First 1,000,000 Profiles. Cell. 2017;171:1437–1452.e17. doi:10.1016/j.cell.2017.10.049.",
  harmonizome:"Rouillard AD, Gundersen GW, Fernandez NF, et al. The harmonizome: a collection of processed datasets gathered to serve and mine knowledge about genes and proteins. Database (Oxford). 2016;2016:baw100. doi:10.1093/database/baw100.",
  cerna:"Li R, Qu H, Wang S, et al. GDCRNATools: an R/Bioconductor package for integrative analysis of lncRNA, miRNA and mRNA data in GDC. Bioinformatics. 2018;34:2515–2517. doi:10.1093/bioinformatics/bty124.",
  obabel:"O'Boyle NM, Banck M, James CA, et al. Open Babel: An open chemical toolbox. J Cheminform. 2011;3:33. doi:10.1186/1758-2946-3-33.",
  pdb:"Berman HM, Westbrook J, Feng Z, et al. The Protein Data Bank. Nucleic Acids Res. 2000;28:235–242. doi:10.1093/nar/28.1.235.",
  pubchem:"Kim S, et al. PubChem 2023 update. Nucleic Acids Res. 2023;51:D1373–D1380. doi:10.1093/nar/gkac956.",
  vina:"Eberhardt J, Santos-Martins D, Tillack AF, et al. AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindings. J Chem Inf Model. 2021;61:3891–3898. doi:10.1021/acs.jcim.1c00203.",
  dorothea:"Garcia-Alonso L, Holland CH, Ibrahim MM, et al. Benchmark and integration of resources for the estimation of human transcription factor activities. Genome Res. 2019;29:1363–1375. doi:10.1101/gr.240663.118.",
  estimate:"Yoshihara K, Shahmoradgoli M, Martínez E, et al. Inferring tumour purity and stromal and immune cell admixture from expression data. Nat Commun. 2013;4:2612. doi:10.1038/ncomms3612.",
  resample:"Ambroise C, McLachlan GJ. Selection bias in gene extraction on the basis of microarray gene-expression data. Proc Natl Acad Sci U S A. 2002;99:6562–6566. doi:10.1073/pnas.102102699.",
  eqtlGen:"Võsa U, Claringbould A, Westra HJ, et al. Large-scale cis- and trans-eQTL analyses identify thousands of genetic loci and polygenic scores that regulate blood gene expression. Nat Genet. 2021;53:1300–1310. doi:10.1038/s41588-021-00913-z.",
  finnGen:"Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. Nature. 2023;613:508–518. doi:10.1038/s41586-022-05473-8.",
  egger:"Bowden J, Davey Smith G, Burgess S. Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. Int J Epidemiol. 2015;44:512–525. doi:10.1093/ije/dyv080.",
  externalMel:"Talantov D, Mazumder A, Yu JX, et al. Novel genes associated with malignant melanoma but not benign melanocytic lesions. Clin Cancer Res. 2005;11:7234–7242. doi:10.1158/1078-0432.ccr-05-0683.",
  cibersort:"Newman AM, Liu CL, Green MR, et al. Robust enumeration of cell subsets from tissue expression profiles. Nat Methods. 2015;12:453–457. doi:10.1038/nmeth.3337.",
  prediction:'Stone M. Cross-validatory choice and assessment of statistical predictions. J R Stat Soc B. 1974;36:111–133. doi:10.1111/j.2517-6161.1974.tb00994.x.',
  pca:"Jolliffe IT, Cadima J. Principal component analysis: a review and recent developments. Philos Trans A Math Phys Eng Sci. 2016;374:20150202. doi:10.1098/rsta.2015.0202.",
  heat:"Eisen MB, Spellman PT, Brown PO, et al. Cluster analysis and display of genome-wide expression patterns. Proc Natl Acad Sci U S A. 1998;95:14863–14868. doi:10.1073/pnas.95.25.14863.",
  dynamicTree:"Langfelder P, Zhang B, Horvath S. Defining clusters from a hierarchical cluster tree: the Dynamic Tree Cut package for R. Bioinformatics. 2008;24:719–720. doi:10.1093/bioinformatics/btm563.",
  spearman:'Spearman C. The proof and measurement of association between two things. Am J Psychol. 1904;15:72–101. doi:10.2307/1412159.',
  go:"Ashburner M, Ball CA, Blake JA, et al. Gene ontology: tool for the unification of biology. The Gene Ontology Consortium. Nat Genet. 2000;25:25–29. doi:10.1038/75556.",
  kegg:"Kanehisa M, Goto S. KEGG: kyoto encyclopedia of genes and genomes. Nucleic Acids Res. 2000;28:27–30. doi:10.1093/nar/28.1.27.",
  mr:"Hemani G, Zheng J, Elsworth B, et al. The MR-Base platform supports systematic causal inference across the human phenome. Elife. 2018;7:e34408. doi:10.7554/elife.34408.",
  coloc:'Giambartolomei C, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. PLoS Genet. 2014;10:e1004383. doi:10.1371/journal.pgen.1004383.',

  mmcp:"Petitprez F, Levy S, Sun CM, et al. The murine Microenvironment Cell Population counter method to estimate abundance of tissue-infiltrating immune and stromal cell populations in murine samples using gene expression. Genome Med. 2020;12:86. doi:10.1186/s13073-020-00783-w.",
  gsva:"Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics. 2013;14:7. doi:10.1186/1471-2105-14-7.",
  gsea:"Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A. 2005;102:15545–15550. doi:10.1073/pnas.0506580102.",
  hub:"Chin CH, Chen SH, Wu HH, et al. cytoHubba: identifying hub objects and sub-networks from complex interactome. BMC Syst Biol. 2014;8 Suppl 4:S11. doi:10.1186/1752-0509-8-s4-s11.",
  consensus:"Wilkerson MD, Hayes DN. ConsensusClusterPlus: a class discovery tool with confidence assessments and item tracking. Bioinformatics. 2010;26:1572–1573. doi:10.1093/bioinformatics/btq170.",
  cox:'Cox DR. Regression models and life-tables. J R Stat Soc B. 1972;34:187–220. doi:10.1111/j.2517-6161.1972.tb00899.x.',
  timeroc:"Blanche P, Dartigues JF, Jacqmin-Gadda H. Estimating and comparing time-dependent areas under receiver operating characteristic curves for censored event times with competing risks. Stat Med. 2013;32:5381–5397. doi:10.1002/sim.5958.",
  glmnet:'Friedman J, Hastie T, Tibshirani R. Regularization paths for generalized linear models via coordinate descent. J Stat Softw. 2010;33(1):1–22. doi:10.18637/jss.v033.i01.',
  dca:"Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. Med Decis Making. 2006;26:565–574. doi:10.1177/0272989x06295361.",
  dgidb:"Cannon M, Stevenson J, Stahl K, et al. DGIdb 5.0: rebuilding the drug-gene interaction database for precision medicine and drug discovery platforms. Nucleic Acids Res. 2024;52:D1227–D1235. doi:10.1093/nar/gkad1040.",
  ppi:"Szklarczyk D, Kirsch R, Koutrouli M, et al. The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. Nucleic Acids Res. 2023;51:D638–D646. doi:10.1093/nar/gkac1000.",
  immune:"Becht E, Giraldo NA, Lacroix L, et al. Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biol. 2016;17:218. doi:10.1186/s13059-016-1070-5.",
  tf:"Han H, Cho JW, Lee S, et al. TRRUST v2: an expanded reference database of human and mouse transcriptional regulatory interactions. Nucleic Acids Res. 2018;46:D380–D386. doi:10.1093/nar/gkx1013.",

  geo:"Edgar R, Domrachev M, Lash AE. Gene Expression Omnibus: NCBI gene expression and hybridization array data repository. Nucleic Acids Res. 2002;30:207–210. doi:10.1093/nar/30.1.207. PMID: 11752295.",
  deletion:"Newman ME. Analysis of weighted networks. Phys Rev E Stat Nonlin Soft Matter Phys. 2004;70:056131. doi:10.1103/physreve.70.056131.",
  cr2:"Pustejovsky JE, Tipton E. Small-sample methods for cluster-robust variance estimation and hypothesis testing in fixed effects models. J Bus Econ Stat. 2018;36:672–683. doi:10.1080/07350015.2016.1247004.",
  wgcna:"Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9:559. doi:10.1186/1471-2105-9-559.",
  voom:"Law CW, Chen Y, Shi W, et al. voom: Precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15:R29. doi:10.1186/gb-2014-15-2-r29.",
  limma:"Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43:e47. doi:10.1093/nar/gkv007.",
  DESeq2:"Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550. doi:10.1186/s13059-014-0550-8.",
  bh:'Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995;57:289–300. doi:10.1111/j.2517-6161.1995.tb02031.x.',
  enrichr:"Chen EY, Tan CM, Kou Y, et al. Enrichr: interactive and collaborative HTML5 gene list enrichment analysis tool. BMC Bioinformatics. 2013;14:128. doi:10.1186/1471-2105-14-128.",
  hallmark:"Liberzon A, Birger C, Thorvaldsdóttir H, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015;1:417–425. doi:10.1016/j.cels.2015.12.004.",
  source:"Raskin L, Fullen DR, Giordano TJ, et al. Transcriptome profiling identifies HMGA2 as a biomarker of melanoma progression and prognosis. J Invest Dermatol. 2013;133:2585–2592. doi:10.1038/jid.2013.197. PMID: 23633021.",
  blca:"Robertson AG, Kim J, Al-Ahmadie H, et al. Comprehensive Molecular Characterization of Muscle-Invasive Bladder Cancer. Cell. 2017;171:540–556.e25. doi:10.1016/j.cell.2017.09.007.",
  context:"Cancer Genome Atlas Network. Genomic Classification of Cutaneous Melanoma. Cell. 2015;161:1681–1696. doi:10.1016/j.cell.2015.05.044. PMID: 26091043."
};

function message(id,text,error=false) {
  $(id).textContent=text;
  $(id).classList.toggle('error',error);
}
async function response(url) {
  let res = await fetch(url);
  if ([502,503,504].includes(res.status) && new URL(url,location.href).origin===location.origin) {
    await new Promise(resolve=>setTimeout(resolve,900));
    res=await fetch(url,{cache:'reload'});
  }
  if (!res.ok) throw Error(`${res.status} — ${url}`);
  return res;
}
async function unzip(res) {
  return new Response(res.body.pipeThrough(new DecompressionStream('gzip'))).text();
}
function table(container, headers, rows) {
  const table = document.createElement('table');
  for (const [part, data, tag] of [['thead',[headers],'th'],['tbody',rows,'td']]) {
    const section = table.createTHead && (part==='thead' ? table.createTHead() : table.createTBody());
    for (const row of data) {
      const tr = section.insertRow();
      for (const val of row) {
        const node = document.createElement(tag);
        if (val instanceof Node) node.append(val);
        else node.textContent=val;
        tr.append(node);
      }
    }
  }
  $(container).replaceChildren(table);
}
function options(id, values, preferred) {
  $(id).replaceChildren(...values.map(([value,label])=>new Option(label,value)));
  if (values.some(([value]) => value===preferred)) $(id).value=preferred;
}
function resetResults() {
  state.planNotes=null;
  state.planName=null;
  document.dispatchEvent(new Event('workbenchresultsreset'));
  resetFlow();
  state.result=null;
  if(typeof resetSampleQC==='function')resetSampleQC();
  if(typeof resetAdvancedReports==='function')resetAdvancedReports();
  state.networkResult=null;
  state.overlap=null;
  state.overlapInfo=null;
  $('vennPanel').hidden=$('overlapDownload').hidden=true;
  message('overlapResult','');
  for(const option of $('direction').querySelectorAll('[value^="module:"]'))option.remove();
  state.expressionResult=null;
  if($('networkFigures'))$('networkFigures').hidden=true;
  if($('networkResults'))$('networkResults').replaceChildren();
  if($('networkTable'))$('networkTable').replaceChildren();
  if($('networkDownloads'))$('networkDownloads').hidden=true;
  document.getElementById('expressionOutput')?.replaceChildren();
  if($('expressionFigure'))$('expressionFigure').hidden=true;
  document.getElementById('networkOutput')?.replaceChildren();
  state.volcanoLabels=[];
  state.ora=null;
  state.enrichments=new Map();
  $('oraHistoryLabel').hidden=true;
  $('wordOptions').hidden=true;
  $('wordChoices').replaceChildren();
  $('resultBody').hidden=true;
  $('resultEmpty').hidden=false;
  $('oraBody').hidden=true;
  $('word').disabled=true;
  for (const panel of document.querySelectorAll('.file-ready')) clearDownload(panel);
  for (const id of ['runStatus','oraStatus','wordStatus']) message(id,'');
}
function eligibleGroups() {
  const counts = new Map();
  for (const {group} of state.samples ?? []) {
    if (group) counts.set(group, (counts.get(group) ?? 0) + 1);
  }
  return counts;
}
function updateContrast(reset = false) {
  const groups = [...eligibleGroups()].filter(([,n]) => n >= 2);
  const items = groups.map(([group,n]) => [group, `${group} (n=${n})`]);
  const ref = reset ? '' : $('reference').value;
  const test = reset ? '' : $('case').value;
  const controls=reset && items.length===2 ? items.filter(([name])=>GeoMatrix.control.test(name)||/^(对照组|正常组|健康组)$/.test(name)) : [];
  options('reference', items, controls.length===1 ? controls[0][0] : ref);
  options('case', items.filter(([group]) => group !== $('reference').value), test);
  const ready = groups.length >= 2;
  for (const id of ['reference','case','confirmGroups']) $(id).disabled = !ready;
  $('run').disabled = !ready || !$('confirmGroups').checked;
  const labeled=eligibleGroups().size;
  message('groupStatus',ready?($('confirmGroups').checked?'':lng('请确认样本分组和比较方向，再运行差异分析。','Confirm sample groups and contrast direction before running differential analysis.')):
    (labeled?lng('差异分析需要两个不同的组，每组至少两个样本。请核对下方样本表。','Differential analysis requires two groups with at least two samples each. Check the sample table.'):
    lng('无法从原始列名可靠获取分组。请选择 GEO 分组字段或在下方样本表手动填写组别。确认后才可以进行差异分析。','Groups could not be inferred reliably from the original sample names. Choose a GEO metadata field or assign groups in the table, then confirm the design.')));
  if (!ready) $('sampleDetails').open = true;
  document.dispatchEvent(new Event('workbenchcontrastchange'));
}
function sampleGroups(render = false, reset = false) {
  const counts = eligibleGroups();
  updateContrast(reset);
  $('summary').textContent = lng(
    `${state.samples.length} 个样本 · ${size(state.matrix.rows.length)} 个表达特征 · ${counts.size} 个已标记组别`,
    `${state.samples.length} samples · ${size(state.matrix.rows.length)} expression features · ${counts.size} labeled groups`);
  if (render) table('samples',[lng('样本 ID','Sample ID'),lng('患者编号','Participant'),lng('样本标题','Sample title'),lng('组别','Group')],state.samples.map(s=>{
    const field = document.createElement('input');
    field.value=s.group;
    field.setAttribute('aria-label',s.id+' group');
    field.addEventListener('input',()=>{s.group=field.value.trim();$('confirmGroups').checked=false;resetResults();sampleGroups();});
    return [s.id,s.participant||'–',s.title||'–',field];
  }));
}
// Keep the scientific source separate from an editable, single-segment export name.
function safeFolderName(input){
  const cleaned=input.normalize('NFC').replace(/[\x00-\x1f\x7f<>:"/\\|?*\u202a-\u202e\u2066-\u2069]+/g,'-');
  const name=Array.from(cleaned.replace(/^[.\s]+/,'')).slice(0,60).join('').replace(/[.\s]+$/,'');
  return /^(con|prn|aux|nul|com[1-9]|lpt[1-9])(?:\.|$)/i.test(name)?'_'+name:name;
}
function datasetFilename(name){
  return state.exportPrefix?state.exportPrefix+'_'+name:name;
}
function uploadedFolderName(){
  return safeFolderName($('exportFolder').value)||$('exportFolder').placeholder;
}
$('exportFolder').oninput=()=>{
  if($('exportFolderLabel').hidden)return;
  const name=uploadedFolderName();
  if(name===state.exportPrefix)return;
  state.exportPrefix=name;
  clearDownload($('wordDownload'));
  clearDownload($('wordDownloadZh'));
  state.planExport?.rename();
};
$('exportFolder').onchange=()=>{
  $('exportFolder').value=uploadedFolderName();
};

function setData(matrix,samples,source,annotation=null,metadata=[]) {
  resetResults();
  $('confirmGroups').checked=false;
  attachClinicalFields(samples,metadata);
  Object.assign(state,{matrix,samples,source,annotation,metadata,gdcEligible:null,gdcCap:null,tcgaProvider:null,tcgaFailed:0,geoCounts:false,geoImport:null,geoTechnology:'unknown',tcga:false,bundledTcga:false,bundledGeo:false,bundledStudy:null,geoFiles:[],geoTitle:'',organism:source==='GSE15605'?'Homo sapiens':''});
  const publicId=/^(?:GSE\d+|TCGA-[A-Z0-9]+)$/i.test(source);
  $('exportFolderLabel').hidden=publicId;
  $('exportFolder').placeholder=safeFolderName(source.replace(/\.(?:tsv|txt|csv)(?:\.gz)?$/i,''))||'Transcriptome';
  $('exportFolder').value=publicId?'':$('exportFolder').placeholder;
  state.exportPrefix=publicId?source.toUpperCase():uploadedFolderName();
  $('geoGroupLabel').hidden=!metadata.length||!/^GSE\d+$/.test(source);
  options('geoGroup', [['',lng('请选分组字段','Choose a metadata field')],...metadata.map((m,i)=>[String(i),m.label])]);
  document.dispatchEvent(new Event('workbenchdatachange'));
  sampleGroups(true, true);
  $('designFields').hidden=false;
  $('method').value='limma';
  $('refLabel').hidden=source==='GSE15605';

}
function clearImportStatus(){
  delete $('geoAnswer').dataset.request;
  $('geoFiles').replaceChildren();
  for(const id of ['geoStatus','tcgaStatus','localStatus','geoAnswer'])message(id,'');
}
$('accession').addEventListener('input',()=>{
  if(!$('geo').disabled)clearImportStatus();
});
$('tcgaAccession').addEventListener('input',()=>{
  if(!$('demo').disabled)clearImportStatus();
});
async function action(button,status,work) {
  if(['demo','upload','tcgaDemo','tcgaImport','tcgaDirectForm'].includes(button))clearImportStatus();
  $('run').disabled = true;
  for (const id of ['demo','geo','upload','enrich','word']) $(id).disabled=true;
  for (const id of ['method','reference','case','alpha','effect','geoGroup','direction','library','oraHistory']) $(id).disabled=true;
  $('samples').inert=true;
  $('wordOptions').disabled=true;
  $('customRef').disabled=true;
  try {await work();}
  catch(error) {message(status,error.message,true);}
  finally {
    for (const id of ['demo','geo','upload','enrich']) $(id).disabled=false;
    for (const id of ['method','reference','case','alpha','effect','geoGroup','direction','library','oraHistory']) $(id).disabled=false;
    $('samples').inert=false;
    $('wordOptions').disabled=false;
    $('customRef').disabled=false;
    if (state.samples) updateContrast();
    $('word').disabled=!state.result;
    document.dispatchEvent(new Event('workbenchactioncomplete'));
  }
}
async function demo() {
  message('geoStatus',lng('正在读取 GEO 示例表达矩阵…','Loading the GEO example matrix…'));
  const [raw,samples,annotation] = await Promise.all([
    response('example.tsv.gz').then(unzip), response('samples.json').then(r=>r.json()), response('gpl570.json').then(r=>r.json())
  ]);
  setData(parseMatrix(raw),samples,'GSE15605',annotation);
  state.bundledGeo=true;
  // Provenance of this bundled Series Matrix. Never infer patient IDs from title suffixes.
  state.bundledStudy={
    platform:'Affymetrix Human Genome U133 Plus 2.0 (GPL570)',
    labelsZh:{'Normal skin':'正常皮肤','Primary melanoma':'原发性黑色素瘤','Melanoma metastasis':'黑色素瘤转移灶'},
    reference:'Raskin L, Fullen DR, Giordano TJ, et al. Transcriptome profiling identifies HMGA2 as a biomarker of melanoma progression and prognosis. J Invest Dermatol. 2013;133:2585–2592. doi:10.1038/jid.2013.197.',
    description:{
      en:'The original study collected primary melanomas, metastases and normal skin, including adjacent samples. The investigators reported follow-up for primary melanomas. The deposited expression matrix contains quantile-normalized, log₂-transformed signals after probe filtering.',
      zh:'原研究采集了原发性黑色素瘤、转移灶和正常皮肤，部分正常皮肤取自病灶邻近部位。原研究报告了原发瘤随访结果。公开表达矩阵已进行分位数标准化、log₂ 转换和探针过滤。'
    }
  };
  message('geoStatus',lng('GSE15605 已导入。请核对分组与比较方向。','GSE15605 loaded. Confirm groups and contrast direction.'));
}
$('demo').onclick=()=>action('demo','geoStatus',demo);
$('geo').onclick=()=>action('geo','geoStatus',async()=>{
  clearImportStatus();
  const id=$('accession').value.trim().toUpperCase();
  if(state.matrix&&id!==state.source){
    $('confirmGroups').checked=false;
    resetResults();
  }
  if (!/^GSE[1-9]\d{0,8}$/.test(id)) throw Error(lng('请输入有效的 GSE 编号。','Enter a valid GSE accession.'));
  await importGeo(id);
});
$('geoGroup').onchange=()=>{
  const field=state.metadata[$('geoGroup').value];
  if (!field) return;
  state.samples.forEach((s,i)=>s.group=field.values[i]);
  $('confirmGroups').checked=false;
  resetResults(); sampleGroups(true);
};
$('upload').onclick=()=>action('upload','localStatus',async()=>{
  const file=$('matrix').files[0];
  if (!file) throw Error(lng('请选择表达矩阵。','Select an expression matrix.'));
  const matrix=parseMatrix(await file.text());
  const sampleTable=$('metadata').files[0];
  const map=new Map();
  const metadata=[];
  if (sampleTable) {
    const [header,...data]=cells(await sampleTable.text()).map(row=>row.map(cell=>cell.trim().replace(/^"|"$/g,'')));
    const columns=header.map(clinicalKey);
    const recognized=header.map((name,i)=>columns[i]||name.toLowerCase()).filter(Boolean);
    if(new Set(recognized).size!==recognized.length)throw Error(lng('样本表中有重复的字段，请核对列名。','Check duplicate clinical column names.'));
    if (!columns.includes('sample')||!columns.includes('group')) throw Error(lng('样本表须包含 sample 和 group（或样本、分组）列。','Include sample and group columns.'));
    for (const row of data) {
      const fields=Object.fromEntries(columns.flatMap((key,i)=>key?[[key,row[i]?.trim()||'']]:[]));
      const id=fields.sample;
      if (!id||map.has(id)) throw Error(lng('样本表有空白或重复样本。','Blank or duplicate sample in metadata.'));
      map.set(id,fields);
    }
    if (!matrix.ids.some(id=>map.has(id))) throw Error(lng('样本表没有与矩阵匹配的样本名。','No metadata sample matches the expression matrix.'));
    // Keep endpoint, time unit and covariate columns aligned by sample ID.
    const byId=new Map(data.map(row=>[row[columns.indexOf('sample')],row]));
    header.forEach((label,i)=>{
      if(label&&!columns[i])metadata.push({label,values:matrix.ids.map(id=>byId.get(id)?.[i]??'')});
    });
  }
  const inferred=matrix.ids.map(id=>id.match(/^(.+?)[_.-](?:rep[_.-]?)?\d+$/i)?.[1]||'');
  const counts=new Map();
  inferred.forEach(x=>counts.set(x,(counts.get(x)||0)+1));
  setData(matrix,matrix.ids.map((id,i)=>({id,group:sampleTable?'':counts.get(inferred[i])>=2?inferred[i]:'',...map.get(id)})),file.name,null,metadata);
  message('localStatus',lng('矩阵已导入。请核对分组与比较方向。','Matrix loaded. Confirm groups and contrast direction.'));
});
$('confirmGroups').onchange=()=>{if(!$('confirmGroups').checked)resetResults();updateContrast();};
for(const id of ['reference','case']) $(id).onchange=()=>{
  $('confirmGroups').checked=false;resetResults();updateContrast();
};
for (const id of ['method','alpha','effect']) $(id).onchange=resetResults;

function geneSymbols(value,organism,renames){
  const parts=String(value??'').split(/\s*\/{2,}\s*|\s*;\s*/);
  return [...new Set(parts.filter(symbol=>/^[A-Za-z][A-Za-z0-9.-]*$/.test(symbol)&&
    !/^(?:ENS[A-Z]*G[0-9]+|AFFX[-.]|ILMN[-.]|NM[.-]\d|NR[.-]\d)/i.test(symbol))
    .map(symbol=>/Homo sapiens/i.test(organism)?(renames[symbol.toUpperCase()]||symbol.toUpperCase()):symbol))];
}
$('run').onclick=()=>action('run','runStatus',()=>runDifferential());
async function runDifferential(options={}){
  if(!options.fold)resetResults();
  const auto=options.planner&&options.autoContrast&&options.autoContrast===toxAutoContrast();
  if(!$('confirmGroups').checked&&!auto)throw Error(lng('请先确认样本分组。','Confirm sample groups first.'));
  const ref=$('reference').value, test=$('case').value, method=$('method').value;
  const alpha=options.alpha??$('alpha').valueAsNumber, effect=options.effect??$('effect').valueAsNumber;
  const adjustedPass=q=>options.strict?q<alpha:q<=alpha;
  const operator=options.strict?'<':'≤';
  const a=[],b=[];
  const samples=options.draw?options.draw.map(x=>x.sample):options.samples??state.samples;
  samples.forEach((s,i)=>{if(options.indices&&!options.indices.has(i))return;if(s.group===ref) a.push(i);if(s.group===test) b.push(i);});
  if (!ref || !test || ref===test || a.length<2 || b.length<2) throw Error(lng('请选择两个不同组，每组至少两个样本。','Select two distinct groups with at least two samples each.'));
  if (!(alpha>0 && alpha<=1 && effect>=0 && Number.isFinite(effect))) throw Error(lng('请输入有效阈值。','Enter valid thresholds.'));
  if (state.tcga && method!=='limma') throw Error(lng('TCGA STAR TPM 已按 log₂(TPM + 1) 导入，请选择 limma。','Choose limma for the TCGA STAR log₂(TPM + 1) matrix.'));
  if (state.geoImport && (state.geoImport.converted || state.geoImport.kind==='log') && method!=='limma') throw Error(lng('该 GEO 矩阵已在对数尺度上，请选择 limma。','Use limma for log-scale GEO expression.'));
  if (state.geoCounts && method==='limma') throw Error(lng('该数据为原始 counts，请选择 limma/voom 或 DESeq2。','Use limma/voom or DESeq2 for these raw counts.'));
  if (state.source==='GSE15605' && method!=='limma') throw Error(lng('示例为 log₂ 微阵列数据，请使用 limma。','This is a log₂ microarray dataset. Use limma.'));
  if(!options.fold)message('runStatus',lng(`正在加载并运行 ${bulkLanguage()} / ${engineMethod(method)}。首次下载依赖可能需要几分钟…`,`Loading and running ${bulkLanguage()} / ${engineMethod(method)}. The first package download may take a few minutes…`));
  const positions=[...a,...b], indices=options.draw?positions.map(i=>options.draw[i].index):positions, labels=[...a.map(()=>0),...b.map(()=>1)];
  const sampleIds=positions.map(i=>samples[i].id);
  const renames=(/Homo sapiens/i.test(state.organism)||$('rpSpecies')?.value==='human')?await response('hgnc-previous-symbols.json').then(res=>res.json()).catch(()=>({})):{};
  const human=/Homo sapiens/i.test(state.organism)||$('rpSpecies')?.value==='human';
  const ensembl=human&&!state.annotation&&state.matrix.rows.some(row=>/^ENSG\d{11}/.test(row.id))?await tcgaSymbols():null;
  const annotation=new Map(state.matrix.rows.map(({id})=>{
    const symbol=state.annotation?state.annotation[id]:ensembl?.[id.split('.')[0]]??id;
    return [id,geneSymbols(symbol,human?'Homo sapiens':state.organism,renames)];
  }));
  // Training folds can repeat columns. Send only the ordered numeric subset to R
  // without retaining a large array of row strings for the duration of the fit.
  const features=state.matrix.rows;
  let input,keys='';
  if(options.fold&&options.training&&new Uint8Array(new Uint16Array([1]).buffer)[0]===1){
    const values=new Float64Array(features.length*indices.length);
    for(let i=0;i<features.length;i++){
      const row=features[i].values;
      for(let j=0;j<indices.length;j++){
        const value=row[indices[j]];
        values[j*features.length+i]=Number.isFinite(value)?value:NaN;
      }
    }
    input={values:new Uint8Array(values.buffer),names:[...sampleIds,...features.map(x=>x.id)].join('\n')};
  }else{
    const lines=[['feature',...sampleIds].join('\t')];
    for(const row of features){
      const values=indices.map(i=>Number.isFinite(row.values[i])?row.values[i]:'NA');
      lines.push([row.id,...values].join('\t'));
    }
    input=lines.join('\n');
    keys=asTsv([['feature','key'],...[...annotation].map(([id,symbols])=>[id,symbols.length===1?'gene:'+symbols[0]:'feature:'+id])]);
  }
  const {differential} = await analysisEngine();
  const design=participantDesign(positions.map(i=>samples[i]));
  let r;
  try{
    r=await differential(input,labels,method,alpha,effect,keys,options.strict,design.repeated?design.ids:null,!options.training,!options.fold);
  }catch(error){
    if(error.environment!=='DESeq2'||options.fold)throw error;
    const rows=[['dataset','stage','status','samples','message','detail'],
      [state.source,'DESeq2','environment limitation',indices.length,'DESeq2 is unavailable in this R environment. No statistical fit was attempted.',error.message.replace(/\s+/g,' ')]];
    const audit=new File(['\uFEFF'+asTsv(rows)],datasetFilename('environment-audit.tsv'),{type:'text/tab-separated-values;charset=utf-8'});
    showDownload($(options.planner?'researchDownload':'runEnvironment'),audit,lng,{manual:true,label:lng('下载环境审计表','Download environment audit')});
    message(options.planner?'researchRunStatus':'runStatus',lng('环境限制 · 当前 R 环境无法加载 DESeq2，尚未拟合模型。可联网安装依赖或选择 limma/voom 后重新运行。','Environment limitation · DESeq2 could not load. Install dependencies or select limma/voom to analyze counts.'));
    return;
  }
  const rows=cells(r.results).slice(1).map(([id,f,p,q])=>{
    const fc=+f, adj=+q;
    const symbols=annotation.get(id)||[];
    return {id,gene:symbols.length===1?symbols[0]:'',symbols,fc,p:+p,q:adj,call:adjustedPass(adj) && fc!==0 && Math.abs(fc)>=effect ? fc>0?'up':fc<0?'down':'' : ''};
  }).sort((a,b)=>a.p-b.p);
  const up=rows.filter(row=>row.call==='up').length, down=rows.filter(row=>row.call==='down').length;
  if(options.fold)return {ref,test,nA:a.length,nB:b.length,alpha,effect,method,rows,indices,design,sampleIds,fitInfo:r.fitInfo};
  state.result={engine:bulkLanguage(),ref,test,nA:a.length,nB:b.length,alpha,effect,operator,method,version:r.version,runtime:r.runtime,rows,up,down,indices,design,fitInfo:r.fitInfo,deseqLocal:r.deseqLocal,
    pca:cells(r.pca).slice(1).map(row=>row.map(Number)),pct:r.pct.split('\n').map(Number),heat:cells(r.heat).slice(1)};
  state.result.cohort=cohortRecord(state.result);
  if(!options.planner&&design.repeated){
    message('runStatus',lng('正在交换配对组织，检查差异基因稳健性…','Checking sensitivity to tissue selection…'));
    await assessSelection(state.result,{tsv(){}});
  }
  resetFlow();
  const calledGenes=advancedGenes(state.result).filter(row=>row.call);
  addFlow(['差异分析','Differential expression'],[engineMethod(method),ref+' → '+test,a.length+' / '+b.length+' samples','FDR '+operator+' '+alpha+' · |log₂FC| ≥ '+effect,rows.length+' '+lng('个检验特征','tested features')+' → '+calledGenes.length+' '+lng('个已注释差异基因','annotated DE genes')+' · '+lng('上调特征 ','Upregulated features ')+up+' / '+lng('下调特征 ','downregulated features ')+down].join(' · '));
  remember();
  renderResults();
  renderWordChoices();
  message('runStatus',lng(`${bulkLanguage()} / ${engineMethod(method)} ${r.version} 已完成。`,`${bulkLanguage()} / ${engineMethod(method)} ${r.version} completed.`));
  if(!options.planner){
    const c=state.result.cohort;
    if(c.sensitivity||c.warnings)$('runStatus').textContent+=' '+(c.sensitivity?.result||'')+' '+c.warnings;
    goToView('charts');
  }
}

function frame(id,title,subtitle,clean=false) {
  const canvas=typeof id==='string'?$(id):id;
  beginPlot(canvas);
  const ctx=figureContext(canvas);
  ctx.setTransform(1,0,0,1,0,0);
  ctx.globalAlpha=1;
  ctx.lineWidth=2;
  ctx.lineJoin='round';
  ctx.lineCap='round';
  ctx.setLineDash([]);
  ctx.textBaseline='alphabetic';
  ctx.fillStyle='#fff';
  ctx.fillRect(0,0,canvas.width,canvas.height);
  ctx.textAlign='center';
  ctx.fillStyle=clean?'#172434':'#172f44';
  ctx.font='bold 45px Arial, sans-serif';
  const titleSize=Math.max(32,Math.min(45,Math.floor(45*(canvas.width-140)/Math.max(1,ctx.measureText(title).width))));
  ctx.font='bold '+titleSize+'px Arial, sans-serif';
  ctx.fillText(title,canvas.width/2,subtitle?78:90,canvas.width-140);
  ctx.fillStyle='#496076';
  ctx.font='27px Arial, sans-serif';
  ctx.fillText(subtitle||'',canvas.width/2,127,canvas.width-152);
  ctx.textAlign='left';
  return ctx;
}
function scatterTick(value,span) {
  const step=Math.abs(span/5)||Math.abs(value/5);
  if(!step||Math.abs(value)<step*1e-8)return '0';
  if(step<.0001||Math.abs(value)>=1e5)return value.toExponential(2).replace('-','−');
  const precision=Math.max(0,Math.ceil(-Math.log10(step))+1);
  return String(+value.toFixed(precision)).replace('-','−');
}
function plotTicks(min,max) {
  if(!(max>min))return [min];
  const target=(max-min)/6;
  const unit=10**Math.floor(Math.log10(target));
  const step=unit*[1,2,2.5,5,10].find(factor=>factor*unit>=target);
  const first=Math.ceil(min/step-1e-10),last=Math.floor(max/step+1e-10);
  return Array.from({length:last-first+1},(_,i)=>(first+i)*step);
}
function plotLegend(ctx,items,y,left,right,boxes=false) {
  ctx.save();
  ctx.textAlign='left';
  ctx.font='28px Arial';
  const gap=58;
  const available=(right-left-gap*(items.length-1))/items.length;
  const widths=items.map(([name])=>Math.min(available,38+ctx.measureText(reportText(name)).width));
  const total=widths.reduce((sum,w)=>sum+w,0)+gap*(items.length-1);
  let x=(left+right-total)/2;
  items.forEach(([name,color],i)=>{
    ctx.fillStyle=color;
    if(boxes)ctx.fillRect(x,y-11,23,22);
    else {
      ctx.beginPath();
      ctx.arc(x+11,y,11,0,2*Math.PI);
      ctx.fill();
    }
    ctx.fillStyle='#1b3043';
    ctx.fillText(name,x+38,y+10,widths[i]-38);
    x+=widths[i]+gap;
  });
  ctx.restore();
}
function scatter(id,title,subtitle,points,xLabel,yLabel,legend,thresholds=[],ellipses=[]) {
  const square=id==='volcano',clean=state.cleanFigures;
  const ctx=frame(id,title,subtitle,clean);
  const style=plotOptions(id);
  const left=183,right=1285,top=180,bottom=1220;
  let xMin=0,xMax=0,yMin=0,yMax=0;
  for (const {x,y} of points.concat(ellipses.flatMap(e=>e.points))) {
    xMin=Math.min(xMin,x);xMax=Math.max(xMax,x);
    yMin=Math.min(yMin,y);yMax=Math.max(yMax,y);
  }
  if (square) {
    xMax=Math.max(Math.abs(xMin),xMax, ...thresholds.filter(([axis])=>axis==='x').map(([,value])=>Math.abs(value)), 0.1);
    xMin=-xMax;
    yMax=Math.max(yMax,...thresholds.filter(([axis])=>axis==='y').map(([,value])=>value),0.1);
  }
  const xPad=(xMax-xMin||1)*.04,yPad=(yMax-yMin||1)*.05;
  const xp=x=>left+(x-xMin+xPad)/(xMax-xMin+2*xPad)*(right-left);
  const yp=y=>bottom-(y-yMin+yPad)/(yMax-yMin+2*yPad)*(bottom-top);
  ctx.font='27px Arial';
  ctx.fillStyle='#25394c';
  ctx.textAlign='center';
  for(const x of plotTicks(xMin,xMax)){
    ctx.strokeStyle='#364b5c';
    ctx.beginPath();ctx.moveTo(xp(x),bottom);ctx.lineTo(xp(x),bottom+10);
    ctx.stroke();
    ctx.fillText(scatterTick(x,xMax-xMin),xp(x),bottom+43,155);
  }
  ctx.textAlign='right';
  for(const y of plotTicks(yMin,yMax)){
    if(!clean && (id!=='pca'||y!==0)){
      ctx.strokeStyle='#e5ebef';
      ctx.beginPath();ctx.moveTo(left,yp(y));ctx.lineTo(right,yp(y));ctx.stroke();
    }
    ctx.strokeStyle='#364b5c';
    ctx.beginPath();ctx.moveTo(left-10,yp(y));ctx.lineTo(left,yp(y));
    ctx.stroke();
    ctx.fillText(scatterTick(y,yMax-yMin),left-20,yp(y)+9,94);
  }
  ctx.save();ctx.beginPath();ctx.rect(left,top,right-left,bottom-top);ctx.clip();
  for (const {color,points,line} of ellipses) {
    ctx.beginPath();
    points.forEach(({x,y},i)=>i ? ctx.lineTo(xp(x),yp(y)) : ctx.moveTo(xp(x),yp(y)));
    if(!line){ctx.closePath();ctx.fillStyle=color;ctx.globalAlpha=(style.fill??14)/100;ctx.fill();ctx.globalAlpha=1;}
    ctx.strokeStyle=color;ctx.lineWidth=3;ctx.globalAlpha=line?1:.8;ctx.stroke();
    ctx.globalAlpha=1;
  }
  if(id==='pca'){
    ctx.setLineDash([6,8]);
    ctx.lineWidth=1.6;
    ctx.strokeStyle='#c1cdd7';
    ctx.beginPath();
    ctx.moveTo(xp(0),top);ctx.lineTo(xp(0),bottom);
    ctx.moveTo(left,yp(0));ctx.lineTo(right,yp(0));
    ctx.stroke();
    ctx.setLineDash([]);
  }
  ctx.setLineDash([10,8]);ctx.lineWidth=2;ctx.strokeStyle='#81909d';
  for (const [axis,k] of thresholds) {
    ctx.beginPath();
    if(axis==='x'){ctx.moveTo(xp(k),top);ctx.lineTo(xp(k),bottom);}
    else {ctx.moveTo(left,yp(k));ctx.lineTo(right,yp(k));}
    ctx.stroke();
  }
  ctx.setLineDash([]);
  for(const p of points){
    ctx.globalAlpha=style.opacity/100*(p.muted ? .48 : 1);
    ctx.fillStyle=p.color;
    ctx.beginPath();ctx.arc(xp(p.x),yp(p.y),p.r,0,2*Math.PI);ctx.fill();
  }
  ctx.globalAlpha=1;
  const renderedLabels=square?drawPointLabels(ctx,points.filter(p=>p.label),xp,yp,{left,right,top,bottom}):[];
  ctx.restore();ctx.lineWidth=2.6;ctx.strokeStyle='#243546';
  ctx.beginPath();ctx.moveTo(left,top);ctx.lineTo(left,bottom);ctx.lineTo(right,bottom);ctx.stroke();
  ctx.fillStyle='#142738';ctx.font='32px Arial';ctx.textAlign='center';
  ctx.fillText(xLabel,(left+right)/2,bottom+92,right-left);
  ctx.save();ctx.translate(50,(top+bottom)/2);ctx.rotate(-Math.PI/2);ctx.fillText(yLabel,0,0,bottom-top);ctx.restore();
  plotLegend(ctx,legend,1373,92,1348);
  return renderedLabels;
}
function drawPointLabels(ctx,points,xp,yp,bounds){
  const boxes=[],applied=[];
  ctx.globalAlpha=1;
  ctx.font='bold 24px Arial';
  ctx.textAlign='left';
  for(const p of points){
    const x=xp(p.x),y=yp(p.y),w=ctx.measureText(p.label).width+28,h=37;
    const candidates=[-44,18,-81,55,-118,92,-155,129].flatMap(dy=>[17,-w-17,60,-w-60].map(dx=>[x+dx,y+dy]));
    const fit=candidates.find(([a,b])=>a>=bounds.left && a+w<=bounds.right && b>=bounds.top && b+h<=bounds.bottom-12 &&
      boxes.every(([c,d,cw,ch])=>a+w+3<c || c+cw+3<a || b+h+3<d || d+ch+3<b));
    if(!fit) continue;
    const [a,b]=fit;
    boxes.push([a,b,w,h]);
    applied.push(p.id);
    ctx.strokeStyle=p.color;ctx.lineWidth=1.8;
    ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(a<x?a+w:a,b+h/2);ctx.stroke();
    ctx.fillStyle='#fff';ctx.fillRect(a,b,w,h);
    ctx.fillStyle='#142738';ctx.fillText(p.label,a+14,b+26);
  }
  return applied;
}
function drawHeat(r) {
  const colors=plotOptions('heat');
  if(!r.fullHeat)r.fullHeat=r.heat;
  const counts={up:0,down:0};
  const byID=new Map(r.rows.map(row=>[row.id,row]));
  r.heat=r.fullHeat.filter(([id])=>++counts[byID.get(id).call]<=colors.limit);
  const status=heatText(r);
  message('heatNote',r.heat.length?lng(`上调 ${status.up} 个 · 下调 ${status.down} 个（每组最多 ${colors.limit} 个）`,`Upregulated: ${status.up} · Downregulated: ${status.down} (up to ${colors.limit} each)`):lng('当前阈值下没有显著差异基因。','No genes passed the current thresholds.'));
  const ctx=frame('heat','Differential expression heatmap',`Ranked by adjusted P · ${status.up} higher and ${status.down} lower in ${r.test}`);
  const actions=document.querySelector('[data-plot=heat]');
  actions.hidden=!r.heat.length;
  if(!r.heat.length){
    ctx.font='34px Arial';ctx.fillText('No genes passed the current thresholds.',76,265);
    return;
  }
  const top=216,height=1030,dy=height/r.heat.length;
  const fontSize=Math.min(28,Math.floor(dy*.78));
  ctx.font=fontSize+'px Arial';
  const maxLabel=Math.max(...r.heat.map(([id])=>ctx.measureText(byID.get(id)?.gene||id).width));
  const left=Math.round(Math.min(384,Math.max(201,maxLabel+82)));
  const gap=8,width=ctx.canvas.width-left-78-gap;
  ctx.textAlign='right';
  const dx=width/r.indices.length;
  r.heat.forEach(([id,...vals],i)=>{
    const row=byID.get(id);
    ctx.fillStyle=colors[row.call];
    ctx.fillRect(left-20,top+i*dy,10,dy-1);
    ctx.fillStyle='#142738';ctx.fillText(row.gene||id,left-34,top+(i+.5)*dy+fontSize*.34,left-68);
    vals.forEach((v,j)=>{
      ctx.fillStyle=heatColor(+v,colors);
      ctx.fillRect(left+j*dx+(j>=r.nA?gap:0),top+i*dy,dx+Math.min(.5,dx*.2),dy-.8);
    });
  });
  ctx.fillStyle=colors.down;ctx.fillRect(left,181,dx*r.nA,24);
  ctx.fillStyle=colors.up;ctx.fillRect(left+dx*r.nA+gap,181,dx*r.nB,24);
  plotLegend(ctx,[[r.ref+' (n = '+r.nA+')',colors.down],[r.test+' (n = '+r.nB+')',colors.up]],1295,75,1365,true);
  ctx.font='26px Arial';
  ctx.textAlign='left';
  const gradient=ctx.createLinearGradient(560,0,1020,0);
  gradient.addColorStop(0,colors.down);
  gradient.addColorStop(.5,'#fafafa');
  gradient.addColorStop(1,colors.up);
  ctx.fillStyle=gradient;
  ctx.fillRect(560,1347,460,24);
  ctx.fillStyle='#233b52';
  ctx.fillText('Row Z-score',310,1369);
  ctx.textAlign='center';
  ctx.fillText('−'+colors.range,520,1369);
  ctx.fillText('0',790,1398);
  ctx.fillText('+'+colors.range,1060,1369);
  ctx.textAlign='left';
}
function heatText(r){
  const directions=new Map(r.rows.map(row=>[row.id,row.call]));
  const up=r.heat.filter(([id])=>directions.get(id)==='up').length;
  return {up,down:r.heat.length-up};
}
// Both modes use the sample covariance of the observed PC scores.
function pcaEllipse(scores,color,mode) {
  const n=scores.length;
  if (n<3) return [];
  const [mx,my]=scores.reduce(([x,y],[a,b])=>[x+a/n,y+b/n],[0,0]);
  let xx=0,yy=0,xy=0;
  for (const [x,y] of scores) {xx+=(x-mx)**2;yy+=(y-my)**2;xy+=(x-mx)*(y-my);}
  if (!(xx>0 && yy>0 && 1-xy*xy/(xx*yy)>1e-12)) return [];
  const f=(n-2)/2*Math.expm1(-2*Math.log(.05)/(n-2));
  const scale=Math.sqrt(mode==='mean'?2*f/(n*(n-2)):-2*Math.log(.05)/(n-1));
  const points=Array.from({length:120},(_,i)=>{
    const t=i*Math.PI/60,c=Math.cos(t),d=Math.sin(t);
    return {x:mx+scale*Math.sqrt(xx)*c,y:my+scale*(xy/Math.sqrt(xx)*c+Math.sqrt(yy-xy*xy/xx)*d)};
  });
  return [{color,points}];
}
function renderResults() {
  const r=state.result;
  $('resultBody').hidden=false;$('resultEmpty').hidden=true;
  const metrics=[[lng('已检验特征','Tested features'),r.rows.length],[lng('上调','Higher'),r.up],[lng('下调','Lower'),r.down]];
  $('metrics').replaceChildren(...metrics.map(([label,count])=>{
    const d=document.createElement('div'),n=document.createElement('strong'),caption=document.createElement('span');
    n.textContent=size(count);caption.textContent=label;d.append(n,caption);return d;
  }));
  table('geneTable',[lng('特征','Feature'),lng('基因符号','Gene symbol'),'log₂FC','P','FDR'],r.rows.slice(0,30).map(row=>[row.id,displaySymbols(row.symbols?.join(' / '))||'–',fmt(row.fc),fmt(row.p),fmt(row.q)]));
  const subtitle=`${r.test} (n=${r.nB}) vs ${r.ref} (n=${r.nA}) · ${enginePlotLabel(r)}`;
  drawVolcano(r,subtitle);
  drawPca(r,subtitle);
  drawHeat(r);
  for(const panel of document.querySelectorAll('.plot-tools[data-key="volcano"]')){
    const [effect,alpha]=panel.querySelectorAll('.plot-cutoffs input');
    effect.value=r.effect;
    alpha.value=r.alpha;
  }
}
function drawVolcano(r,subtitle=r.test+' (n='+r.nB+') vs '+r.ref+' (n='+r.nA+') · '+enginePlotLabel(r)){
  const labels=new Map((state.volcanoLabels||[]).map(row=>[row.id,row.label]));
  const style=plotOptions('volcano');
  const volcanoColors={up:style.up,down:style.down,'':style.neutral};
  const dots=r.rows.map(row=>({x:row.fc,y:-Math.log10(Math.max(1e-300,row.q)),id:row.id,r:row.call?style.radius:style.radius*.6,muted:!row.call,color:volcanoColors[row.call],label:labels.get(row.id)})).sort((a,b)=>a.r-b.r);
  state.renderedVolcanoLabels=scatter('volcano','Differential expression volcano plot',subtitle,dots,'log₂ fold change','−log₁₀ adjusted P',
    [[`Higher (${size(r.up)})`,volcanoColors.up],[`Lower (${size(r.down)})`,volcanoColors.down],['Other',volcanoColors['']]], [['x',-r.effect],['x',r.effect],['y',-Math.log10(r.alpha)]]);
}
function ellipseDescription(mode){
  return mode==='mean'?'95% confidence region for group means':mode==='samples'?'95% normal-theory sample distribution ellipse':'';
}
function drawPca(r,subtitle=`${r.test} (n=${r.nB}) vs ${r.ref} (n=${r.nA}) · ${enginePlotLabel(r)}`){
  const mode=$('ellipseMode').value;
  const colors=plotOptions('pca');
  const ellipses=mode==='off'?[]:[...pcaEllipse(r.pca.slice(0,r.nA),colors.ellipseDown,mode),...pcaEllipse(r.pca.slice(r.nA),colors.ellipseUp,mode)];
  const description=ellipseDescription(mode);
  const note=mode==='mean'?lng('表示组中心的不确定性，样本越多通常越小。','Uncertainty in each group mean typically shrinks with sample size.'):
    mode==='samples'?lng('根据组内协方差绘制的模型分布范围，用于查看样本分散程度。','Normal-theory contours describe within-group sample dispersion.'):'';
  message('ellipseNote',note+(mode!=='off'&&ellipses.length<2?lng(' 部分组样本少于 3 个或协方差退化，未绘制椭圆。',' Groups with fewer than three samples or singular covariance have no ellipse.'):''));
  scatter('pca','Principal component analysis',subtitle+(ellipses.length?' · '+description:''),r.pca.map(([x,y],i)=>({x,y,r:colors.radius,color:i<r.nA?colors.down:colors.up})),
    `PC1 (${r.pct[0].toFixed(1)}%)`,`PC2 (${r.pct[1].toFixed(1)}%)`,[[r.ref,colors.down],[r.test,colors.up]],[],ellipses);
}
$('ellipseMode').onchange=()=>{
  if(!state.result)return;
  clearDownload(document.querySelector('[data-plot=pca]').nextElementSibling);
  updatePresentation($('pca'),'pca');
};
function bindFigureDownloads(actions){
  const panel=document.createElement('div');
  panel.className='file-ready';
  panel.setAttribute('aria-live','polite');
  actions.after(panel);
  for (const kind of ['pdf','png','tiff','svg']) {
    const button=document.createElement('button');
    button.className='secondary';
    button.textContent=kind.toUpperCase();
    button.onclick=async()=>{
      for (const control of actions.querySelectorAll('button')) control.disabled=true;
      const generation = clearDownload(panel);
      panel.textContent=lng('正在生成文件…','Preparing file…');
      try {
        const file=await figureFile($(actions.dataset.plot),kind);
        if (panel.dataset.generation===generation) showDownload(panel,file,lng);
      } catch (error) {
        if (panel.dataset.generation===generation) panel.textContent=lng('生成失败：','Export failed: ')+error.message;
      } finally {
        for (const control of actions.querySelectorAll('button')) control.disabled=false;
      }
    };
    actions.append(button);
  }
}
for(const actions of document.querySelectorAll('[data-plot]'))bindFigureDownloads(actions);
const asTsv = rows=>rows.map(row=>row.map(v=>String(v).replace(/[\r\n\t]/g,' ')).join('\t')).join('\n')+'\n';
function saveTsv(button, rows, name) {
  const control=$(button);
  let panel=$(button+'Feedback');
  if(!panel){
    panel=document.createElement('span');
    panel.id=button+'Feedback';
    panel.className='file-ready download-feedback';
    panel.setAttribute('role','status');
    control.after(panel);
  }
  const filename=control.closest('#genetics')?name:datasetFilename(name);
  showDownload(panel,new File([resultTable(rows)],filename,{type:'text/tab-separated-values'}),lng);
}
$('genes').onclick=()=>saveTsv('genes',[['feature','gene_symbol','log2FC','p_value','FDR','direction'],...state.result.rows.map(r=>[r.id,r.symbols.join(' / '),r.fc,r.p,r.q,r.call])],'differential.tsv');
function splitGeneList(raw){
  return raw.normalize('NFKC').split(/[\s,;、，；]+/u).filter(Boolean);
}
function drawVenn(inputSize,degSize,overlapSize){
  const ctx=frame('venn','Gene list overlap','Unique gene symbols · schematic Venn diagram');
  const radius=370,y=745;
  const style=plotOptions('venn');
  for(const [x,stroke] of [[505,style.first],[935,style.second]]){
    ctx.beginPath();ctx.arc(x,y,radius,0,Math.PI*2);
    ctx.globalAlpha=style.fill/100;
    ctx.fillStyle=stroke;
    ctx.fill();
    ctx.globalAlpha=1;
    ctx.strokeStyle=stroke;ctx.lineWidth=5;ctx.stroke();
  }
  ctx.textAlign='center';ctx.fillStyle='#182a47';ctx.font='bold 34px Arial';
  ctx.fillText('Gene list A',395,300);
  ctx.fillText('Gene list B',1045,300);
  ctx.font='bold 67px Arial';
  ctx.fillText(size(inputSize-overlapSize),390,y+23);
  ctx.fillText(size(overlapSize),720,y+23);
  ctx.fillText(size(degSize-overlapSize),1050,y+23);
  ctx.font='29px Arial';ctx.fillStyle='#465675';
  ctx.fillText('A only',390,y+74);ctx.fillText('Shared',720,y+74);ctx.fillText('B only',1050,y+74);
}
$('overlap').onclick=()=>calculateOverlap();
function calculateOverlap(module=''){
  const first=new Map(splitGeneList($('overlapInput').value).map(g=>[g.toUpperCase(),g]));
  const second=new Set(splitGeneList($('overlapOther').value).map(g=>g.toUpperCase()));
  clearDownload(document.querySelector('[data-plot=venn]').nextElementSibling);
  state.overlap=null;
  state.overlapInfo=null;
  $('vennPanel').hidden=true;
  $('overlapDownload').hidden=true;
  invalidateWord();
  if(!first.size||!second.size){
    message('overlapResult',lng('请在两个框中各输入至少一个基因。','Enter at least one gene in each list.'));
    renderWordChoices();
    return;
  }
  state.overlap=[...first.keys()].filter(g=>second.has(g)).map(g=>first.get(g)).sort();
    addFlow(['基因交集','Gene overlap'],first.size+' ∩ '+second.size+' → '+state.overlap.length+' genes');
  state.overlapInfo={module,a:first.size,b:second.size};
  const n=state.overlap.length;
  message('overlapResult',lng(
    `列表 A ${size(first.size)} 个 · 列表 B ${size(second.size)} 个 · 交集 ${size(n)} 个`,
    `List A ${size(first.size)} · List B ${size(second.size)} · Shared ${size(n)}`)+(n?' · '+state.overlap.slice(0,18).join(', '):''));
  drawVenn(first.size,second.size,n);
  $('vennPanel').hidden=false;
  $('overlapDownload').hidden=false;
  renderWordChoices();
  refreshAdvancedGuides();
}
$('overlapDownload').onclick=()=>saveTsv('overlapDownload',[['gene'],...state.overlap.map(g=>[g])],'overlap.tsv');
const libraries={
  hallmark:['MSigDB Hallmark 2020','hallmark.gmt'],
  bp:['GO Biological Process 2023','GO_Biological_Process_2023.gmt'],
  mf:['GO Molecular Function 2023','GO_Molecular_Function_2023.gmt'],
  cc:['GO Cellular Component 2023','GO_Cellular_Component_2023.gmt'],
  reactome:['Reactome 2022 (Enrichr)','Reactome_2022.gmt'],
  kegg:['KEGG Human 2021','KEGG_2021_Human.gmt']
};
const directionLabel=direction=>({
  all:lng('全部差异基因','All significant genes'),
  up:lng('上调基因','Higher expression'),
  down:lng('下调基因','Lower expression')
})[direction];
function enrichmentSources(){
  const rows=state.result?.rows||[];
  const measured=new Map();
  for(const row of rows)if(row.gene&&!measured.has(row.gene))measured.set(row.gene,row.call);
  const sources=new Map();
  const add=(id,zh,en,whyZh,whyEn,count,input=0,genes=null)=>{
    sources.set(id,{label:lng(zh,en),labels:[zh,en],english:en,why:lng(whyZh,whyEn),count,input,genes});
  };
  const totals={up:0,down:0};
  for(const call of measured.values())if(call==='up'||call==='down')totals[call]++;
  add('all','全部差异基因','All significant genes','找两组之间共同受影响的功能主题。','Find functional themes among genes that differ between groups.',totals.up+totals.down);
  add('up','上调基因','Higher expression','聚焦比较组表达升高的基因。','Focus on genes with higher expression in the comparison group.',totals.up);
  add('down','下调基因','Lower expression','聚焦比较组表达降低的基因。','Focus on genes with lower expression in the comparison group.',totals.down);
  const network=state.networkResult;
  if(network){
    const members=new Map();
    for(const [,name,gene] of cells(network.files.modules).slice(1)){
      if(!gene)continue;
      if(!members.has(name))members.set(name,new Set());
      members.get(name).add(gene);
    }
    for(const [name] of network.modules){
      add('module:'+name,'WGCNA 模块 '+name,'WGCNA module '+name,'解读选定模块的功能。背景为本次构建网络时纳入的已注释基因。','Interpret the selected module against mapped genes used to build the network.',members.get(name)?.size||0);
    }
  }
  const picked=(id,zh,en,whyZh,whyEn,list)=>{
    if(!list?.length)return;
    const canonical=new Map([...measured.keys()].map(g=>[g.toUpperCase(),g]));
    const input=new Set(list.map(g=>String(g).trim().toUpperCase()).filter(Boolean));
    const matched=new Set([...input].map(g=>canonical.get(g)).filter(Boolean));
    add(id,zh,en,whyZh,whyEn,matched.size,input.size,matched);
  };
  const reports=state.advancedReports||{};
  picked('overlap','韦恩图交集基因','Venn overlap genes','解读两份基因列表共有的功能。','Interpret the function of genes shared by both lists.',state.overlap);
  picked('ppi','PPI 枢纽基因（前 20）','Top 20 PPI hubs by degree','查看网络高连接候选基因的功能。','Inspect functions of the most connected candidate genes.',reports.ppi?.rows.slice(1,21).map(row=>row[0]));
  const tf=reports.tf?.rows[1];
  if(tf)picked('tf','首位 TF 的匹配靶基因 · '+tf[0],'Matched targets of top TF '+tf[0],'查看首位 TF 的候选靶基因集中在哪些功能。','Inspect functional themes among candidate targets of the top TF.',tf[2].split(';'));
  const gsea=reports.gsea?.rows[1];
  if(gsea&&gsea[5]<=state.result.alpha)picked('gsea','GSEA 核心基因 · '+gsea[0],'Leading-edge genes from '+gsea[0],'可用不同基因集库探索相关功能，结果基于同一批样本。','Explore related functions using a different library. Results use the same samples.',gsea[6].split(';'));
  return sources;
}
function updateEnrichmentSources(recommended=''){
  const sources=enrichmentSources();
  const current=$('direction').value;
  const preferred=sources.get(recommended)?.count?recommended:sources.has(current)?current:'all';
  options('direction',[...sources].map(([id,item])=>[id,item.label+' ('+size(item.count)+')']),preferred);
  for(const option of $('direction').options)option.disabled=!sources.get(option.value).count;
  if(!sources.get(preferred)?.count){
    const first=[...sources].find(([,item])=>item.count);
    if(first)$('direction').value=first[0];
  }
  describeEnrichmentSource(sources);
}
function describeEnrichmentSource(sources=enrichmentSources()){
  const blocked=$('direction').value==='gsea'?state.advancedReports?.gsea?.library:null;
  for(const option of $('library').options)option.disabled=option.value===blocked;
  if($('library').value===blocked)$('library').selectedIndex=[...$('library').options].findIndex(option=>!option.disabled);
  const source=sources.get($('direction').value);
  if(!source?.count){
    message('oraSourceHint',lng('当前没有可用于富集的已注释基因。','No annotated genes are available for enrichment.'));
    return;
  }
  message('oraSourceHint',source.why+(source.input?lng(
    ` 已匹配当前表达背景中的 ${size(source.count)} / ${size(source.input)} 个基因。`,
    ` ${size(source.count)} / ${size(source.input)} genes match the measured background.`):''));
}
$('direction').addEventListener('change',()=>describeEnrichmentSource());
function oraSourceLabel(o,english=false){
  if(o.sourceLabels)return english?o.sourceLabels[1]:lng(...o.sourceLabels);
  if(o.module)return (english?'WGCNA module ':lng('WGCNA 模块 ','WGCNA module '))+o.module;
  return english?({all:'all significant genes',up:'higher-expression genes',down:'lower-expression genes'})[o.direction]:directionLabel(o.direction);
}
const enrichmentLabel=o=>libraries[o.library][0]+' · '+oraSourceLabel(o);
function invalidateWord(){
  clearDownload($('wordDownload'));
  clearDownload($('wordDownloadZh'));
  message('wordStatus','');
}
function renderWordChoices(){
  if(!state.result) return;
  const previous=new Map([...$('wordChoices').querySelectorAll('input')].map(i=>[i.value,i.checked]));
  const choices=[
    ['volcano',lng('差异表达摘要与火山图','Differential expression summary and volcano plot')],
    ['pca',lng('PCA 与椭圆','PCA and ellipses')],
    ...(state.result.heat.length?[['heat',lng('表达热图','Expression heatmap')]]:[]),
    ...(typeof hasSampleQC==='function'&&hasSampleQC()?[['qc',lng('样本相关性质控','Sample correlation QC')]]:[]),
    ...['mr','coloc'].filter(key=>$(key+'Result')&&!$(key+'Result').hidden).map(key=>[key,key==='mr'?'MR':'Coloc']),
    ...(state.networkResult?[['wgcna',lng('WGCNA 模块结果','WGCNA module results')]]:[]),
    ...(state.expressionResult?[['expression',lng('基因表达与相关性','Gene expression and correlation')]]:[]),
    ...Object.keys(state.advancedReports||{}).map(key=>['advanced:'+key,lng(...advancedNames[key])]),
    ...[...(state.personalReports||[])].filter(([key])=>key!=='docking').map(([key,report])=>['personal:'+key,report.name]),
    ...(state.overlap?[['overlap',lng('基因列表交集','Gene list overlap')]]:[]),
    ...[...state.enrichments].map(([key,o])=>[key,enrichmentLabel(o)])
  ];
  $('wordChoices').replaceChildren(...choices.map(([value,name])=>{
    const label=document.createElement('label'), input=document.createElement('input');
    input.type='checkbox';input.value=value;input.checked=previous.get(value)??!['gsea','ppi','tf'].includes(state.enrichments.get(value)?.direction);
    label.append(input,document.createTextNode(name));return label;
  }));
  $('wordOptions').hidden=false;
}
$('wordChoices').onchange=invalidateWord;
$('customRef').oninput=invalidateWord;
function selectOra(key){
  state.ora=state.enrichments.get(key);
  if ($('downloadOraFile')) clearDownload($('downloadOraFile'));
  clearDownload(document.querySelector('[data-plot=pathways]').nextElementSibling);
  renderOra();
}
$('oraHistory').onchange=()=>selectOra($('oraHistory').value);
$('enrich').onclick=()=>action('enrich','oraStatus',()=>runEnrichment());
async function runEnrichment(){
  message('oraStatus',lng('正在运行富集…','Running enrichment…'));
  const library=$('library').value,direction=$('direction').value;
  const measured=advancedGenes(state.result).length;
  if(measured<MIN_ORA_BACKGROUND)throw Error(lng('仅有 '+measured+' 个已测符号，低于 '+MIN_ORA_BACKGROUND+'，跳过过度富集分析。','Measured background too small for ORA ('+measured+' < '+MIN_ORA_BACKGROUND+').'));
  const source=enrichmentSources().get(direction);
  if(!source?.count)throw Error(lng('请选择一个有可匹配基因的基因集。','Select a gene set with matched genes.'));
  if(direction==='gsea'&&library===state.advancedReports?.gsea?.library)throw Error(lng('请选择与 GSEA 不同的基因集库。','Choose a different gene-set library from the original GSEA.'));
  const gmt=await response(libraries[library][1]).then(res=>res.text());
  const module=direction.startsWith('module:')?direction.slice(7):'';
  const networkRows=module&&state.networkResult?cells(state.networkResult.files.modules).slice(1):null;
  if(module&&(!networkRows||!state.networkResult.modules.some(([name])=>name===module)))
    throw Error(lng('请先运行 WGCNA，再选择有效的模块。','Run WGCNA and select an available module.'));
  const rows=networkRows?networkRows.map(([,name,gene])=>({gene,call:name===module?'up':''})).sort((a,b)=>Number(Boolean(b.call))-Number(Boolean(a.call))):source.genes?state.result.rows.map(row=>({gene:row.gene,call:source.genes.has(row.gene)?'up':''})):state.result.rows;
  const ora=overrepresentation(rows,gmt,module||source.genes?'all':direction);
  if (!ora.terms.length) throw Error(lng('没有可用于富集的基因或可匹配的通路。自有数据请使用人类基因符号。','No selected genes or matching terms. Use human gene symbols for uploaded data.'));
  addFlow(['通路富集','Pathway enrichment'],source.label+' → '+ora.count+' '+lng('个输入基因','input genes')+' → '+libraries[library][0]+' · '+ora.terms.filter(t=>t.q<=state.result.alpha).length+' '+lng('条通路通过 FDR','terms passing FDR')+' ≤ '+state.result.alpha);
  const baseKey=library+'-'+direction;
  const fingerprint=source.genes?[...source.genes].sort().join('\t'):'';
  const existing=[...state.enrichments.values()].find(o=>o.library===library&&o.direction===direction&&o.fingerprint===fingerprint);
  const key=existing?.key||(source.genes?baseKey+'-'+(state.enrichments.size+1):baseKey);
  state.enrichments.set(key,{...ora,alpha:existing?.alpha??state.result.alpha,style:existing?.style??plotDefaults("pathways"),library,key,module,sourceLabels:source.genes?source.labels:null,direction,fingerprint});
  refreshAdvancedGuides();
  $('oraHistoryLabel').hidden=false;
  options('oraHistory',[...state.enrichments].map(([k,o])=>[k,enrichmentLabel(o)]),key);
  selectOra(key);
  invalidateWord();
  renderWordChoices();
}
function renderOra(){
  const o=state.ora;
  syncEditors('pathways');
  for(const field of document.querySelectorAll('[data-ora-fdr]'))field.value=o.alpha;
  $('oraBody').hidden=false;
  const n=o.terms.filter(t=>t.q<=o.alpha).length;
  message('oraStatus',enrichmentLabel(o)+' · '+lng(
    `输入 ${o.count} 个基因，背景 ${o.size} 个，${n} 个条目 FDR ≤ ${o.alpha}。`,
    `${o.count} input genes, ${o.size} background genes, ${n} terms with FDR ≤ ${o.alpha}.`));
  table('oraTable',[lng('条目','Term'),lng('重叠','Overlap'),lng('背景条目大小','Term size'),'P','FDR'],o.terms.slice(0,15).map(t=>[t.name,t.overlap.length,t.size,fmt(t.p),fmt(t.q)]));
  drawOra(o,$('pathways'),o.alpha);
}
function drawOra(o,canvas,alpha){
  const ctx=frame(canvas,libraries[o.library][0]+' enrichment',`${o.count} selected genes · ${o.size} measured gene symbols · ${oraSourceLabel(o,true)}`);
  const style=o.style||plotOptions('pathways');
  const terms=o.terms.filter(t=>t.overlap.length).slice(0,style.limit);
  const score=q=>-Math.log10(Math.max(q,1e-300));
  const max=Math.max(1,...terms.map(t=>score(t.q)));
  const maxHits=Math.max(1,...terms.map(t=>t.overlap.length));
  const left=610,right=1290,top=235,bottom=1210;
  const x=value=>left+(right-left)*value/max;
  ctx.font='26px Arial';
  for(let i=0;i<=4;i++){
    const v=max*i/4,px=x(v);
    ctx.strokeStyle='#e3eaf5';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(px,top-30);ctx.lineTo(px,bottom);ctx.stroke();
    ctx.textAlign='center';ctx.fillStyle='#51607a';ctx.fillText(v.toFixed(1),px,bottom+42);
  }
  terms.forEach((t,i)=>{
    const y=top+(i+.5)*(bottom-top)/terms.length,point=x(score(t.q));
    const pass=o.strict?t.q<alpha:t.q<=alpha;
    const color=pass?style.significant:style.other;
    ctx.fillStyle='#182a47';ctx.textAlign='right';ctx.fillText(t.name,left-26,y+8,left-95);
    ctx.strokeStyle=color;ctx.globalAlpha=.52;ctx.lineWidth=5;ctx.beginPath();ctx.moveTo(left,y);ctx.lineTo(point,y);ctx.stroke();
    ctx.globalAlpha=1;ctx.beginPath();ctx.arc(point,y,6+(style.radius-6)*Math.sqrt(t.overlap.length/maxHits),0,Math.PI*2);
    ctx.fillStyle=color;ctx.fill();ctx.strokeStyle='#fff';ctx.lineWidth=3;ctx.stroke();
  });
  ctx.fillStyle='#182a47';ctx.textAlign='center';ctx.font='bold 27px Arial';ctx.fillText('−log₁₀(FDR)',(left+right)/2,1303);
  ctx.font='23px Arial';ctx.fillText('Dot size: overlapping genes   ·   FDR '+(o.strict?'< ':'≤ ')+alpha,(left+right)/2,1350);
}
$('downloadOra').onclick=()=>saveTsv('downloadOra',[['term','size','overlap','p_value','FDR','genes'],...state.ora.terms.map(t=>[t.name,t.size,t.overlap.length,t.p,t.q,t.overlap.join(';')])],state.ora.key+'.tsv');

const historyKey=personalWorkspace?'transcriptomeHistory-personal-v1':'transcriptomeHistory-research-v1';
let sessionHistory=[];
function saveHistory(rows){
  sessionHistory=rows;
  try {localStorage.setItem(historyKey,JSON.stringify(rows));}
  catch { /* Keep history for the current page if storage is unavailable. */ }
}
function readHistory(){
  return sessionHistory;
}
function trimHistory(rows){
  const beginning=Date.now()-30*86400000;
  return [...rows.filter(row=>row.pinned),...rows.filter(row=>!row.pinned && Date.parse(row.at)>=beginning).slice(0,50)];
}
try {
  const saved=JSON.parse(localStorage.getItem(historyKey)||'[]');
  if(Array.isArray(saved)) saveHistory(trimHistory(saved.filter(row=>row && Number.isFinite(Date.parse(row.at))).map(row=>({...row,id:row.id||crypto.randomUUID()}))));
} catch { /* Unavailable storage does not prevent analysis. */ }
function remember(){
  const {ref,test,method,version,rows,up,down,alpha,effect}=state.result;
  const latest={id:crypto.randomUUID(),source:state.source,at:new Date().toISOString(),ref,test,method,version,tested:rows.length,up,down,alpha,effect};
  saveHistory(trimHistory([latest,...readHistory()]));
  renderHistory();
}
function rememberModule(method,summary){
  if(!personalWorkspace)return;
  const {ref='',test='',alpha='',effect=''}=state.result||{};
  const latest={id:crypto.randomUUID(),source:state.source||'User input',at:new Date().toISOString(),ref,test,method,version:'',alpha,effect,summary,up:0,down:0};
  saveHistory(trimHistory([latest,...readHistory()]));
  renderHistory();
}
function renderHistory(){
  const history=readHistory();
  $('historyTable').replaceChildren();
  if(!history.length)return;
  table('historyTable',[lng('时间','Time'),lng('来源','Source'),lng('比较组 / 参照组','Contrast'),lng('方法','Method'),'FDR','|log₂FC|',lng('通过阈值','Passing'),lng('保留','Keep')],history.map(h=>{
    const button=document.createElement('button');
    button.className='secondary';
    button.textContent=h.pinned?lng('取消置顶','Unpin'):lng('置顶','Pin');
    button.setAttribute('aria-pressed',String(Boolean(h.pinned)));
    button.onclick=()=>{
      const next=history.map(row=>row.id===h.id?{...row,pinned:!row.pinned}:row);
      saveHistory(trimHistory(next.sort((a,b)=>Date.parse(b.at)-Date.parse(a.at))));
      renderHistory();
    };
    return [new Date(h.at).toLocaleString(),h.source,h.test+' / '+h.ref,h.method+' '+h.version,h.alpha,h.effect,h.summary||h.up+h.down,button];
  }));
}

async function lookupReference(input) {
  const match=input.match(/^(?:https?:\/\/pubmed\.ncbi\.nlm\.nih\.gov\/)?(\d{1,9})\/?$/i);
  if (match) {
    const data=await response('https://www.ebi.ac.uk/EuropePMC/webservices/rest/search?format=json&query='+encodeURIComponent('EXT_ID:'+match[1]+' AND SRC:MED')).then(r=>r.json());
    const ref=data.resultList.result[0];
    if(ref?.pmid===match[1])return citationRecord(ref);
  } else {
    const doi=input.replace(/^https?:\/\/(?:dx\.)?doi\.org\//i,'');
    if (/^10\.\d{4,9}\/\S+$/.test(doi)) {
      const item=(await response('https://api.crossref.org/works/'+encodeURIComponent(doi)).then(r=>r.json())).message;
      if(item?.DOI)return citationRecord(item);
    }
  }
  throw Error(lng('未能核验文献，请检查 DOI 或 PubMed 编号。','Reference verification failed. Check the DOI or PMID.'));
}
$('word').onclick=()=>action('word','wordStatus',()=>buildManuscript());
async function buildManuscript({download=true,pageExport,plan}={}){
  clearDownload($('wordDownload'));
  clearDownload($('wordDownloadZh'));
  const generation=$('wordDownload').dataset.generation;
  message('wordStatus',lng('正在编排中英文手稿…','Preparing Chinese and English drafts…'));
  const r=state.result,example=state.source==='GSE15605',isGeo=/^GSE\d+$/.test(state.source);
  // Supplementary material and discussion move after the main results.
  // Resolve typed citation markers only after the final reading order is known.
  const cite=key=>{
    if(!papers[key])throw Error('Missing citation for '+key);
    return '\u001e'+key+'\u001f';
  };
  const source=state.tcga?`Public STAR TPM expression for ${state.source} was obtained from ${state.tcgaProvider==='gdc'?'the NCI Genomic Data Commons STAR quantification files (https://api.gdc.cancer.gov)':'the UCSC Xena GDC Hub (https://gdc.xenahubs.net)'}. Protein-coding genes were retained. TCGA sample codes 01 and 11 identified primary tumor and solid normal tissue, respectively. Samples were linked by their participant barcode.`:isGeo?`Expression data and sample annotations were obtained from the Gene Expression Omnibus (${state.source}; ${geoUrl(state.source)}) ${cite('geo')}.`:
    'A user-provided tab-separated expression matrix and confirmed sample labels were used.';
  const supplement=state.tcga?' Expression was supplied as log2(TPM + 1). The coefficient estimates the difference on that transformed scale.'+(state.tcgaProvider==='gdc'?' The GDC query prioritized complete pairs within a download limit of '+state.gdcCap+' samples per group.'+(state.tcgaFailed?` ${state.tcgaFailed} sample files failed to load and were excluded.`:''):''):state.geoFiles.length?' GEO input files: '+state.geoFiles.join(', ')+'.':'';
  const cohort=r.cohort;
  const clinical=compositionAudit(r);
  const sensitivity=cohort.sensitivity;
  if(!r.flagSummary){
    const inspection={notes:[],tsv(){}};
    inspectPca(r,inspection);
    r.pcaFlags=inspection.flags;
  }
  const design=`The log2 fold change was defined as ${r.test} relative to ${r.ref}.`;
  const method=pythonPlan()?(r.method==='voom'?
    `We fitted weighted linear models with empirical Bayes variance moderation in Python ${cite('voom')}. ${countProtocol(r)} PCA and heatmaps used log2 counts per million.`:
    `We fitted linear models to normalized log2 expression with empirical Bayes variance moderation in Python ${cite('limma')}.`):
    r.method==='voom'?`Raw integer counts were analyzed using limma ${r.version} ${cite('voom')}. ${countProtocol(r)} PCA and heatmaps used voom log2 counts per million.`:
    r.method==='limma'?`Differential expression was tested using limma ${r.version} linear models and empirical Bayes moderation ${cite('limma')}. The input consisted of normalized log2 expression.`:
    `DESeq2 ${r.version} was applied to raw integer counts with a negative binomial model ${cite('DESeq2')}. Features with total counts below 10 were excluded before fitting. PCA and heatmaps used log2 normalized counts plus one.`;
  const stats=`Benjamini–Hochberg correction was applied ${cite('bh')}. Features met the analysis threshold when adjusted P ${r.operator||"≤"} ${r.alpha} and absolute log2 fold change ≥ ${r.effect}. Rows missing finite measurements in selected samples or finite test statistics were excluded from the reported table.`;
  const selected=!download&&state.planName?new Set(['volcano','pca',...(r.heat.length?['heat']:[])]):new Set([...$('wordChoices').querySelectorAll('input:checked')].map(i=>i.value));
  if(!selected.size) throw Error(lng('请至少选择一项结果。','Select at least one result.'));
  const figures=[],figureGroups=new Map(),result=[],personalDiscussion=[];
  const heading=(section,title)=>section.push({heading:title});
  const usedPanels=new Map();
  const plotNames=new Map((state.planNotes||[]).filter(n=>n.figure).map(n=>[n.figure,n.plotName]));
  const figure=(canvas,legend,group,key=plotNames.get(canvas)||canvas.id||canvas.dataset.figureKey)=>{
    if(usedPanels.has(canvas))return usedPanels.get(canvas);
    let entry=group?figureGroups.get(group):null;
    if(!entry){
      const supplement=Boolean(group?.startsWith('supp-'));
      const ordinal=figures.filter(f=>f.supplement===supplement).length+1;
      entry={number:supplement?'S'+ordinal:ordinal,supplement,panels:[]};
      figures.push(entry);
      if(group)figureGroups.set(group,entry);
    }
    entry.panels.push({canvas,legend,key});
    usedPanels.set(canvas,'Figure '+entry.number);
    return `Figure ${entry.number}`;
  };
  const overview=state.planNotes?.find(note=>note.overview);
  const overviewLabel=overview&&figure(overview.overview,overview.caption,'overview','Study-workflow');
  const mapping=r.mapping||symbolAudit(r);
  const methods=[];
  heading(methods,'Data source and differential expression');
  const geoNote=isGeo?geoMethodNote(state.geoImport,false):'';
  methods.push(source+supplement+geoNote,cohort.summary+' '+r.fitInfo,design,method,stats,mapping.rules);
  if(r.design.known<cohort.n)methods.push('Samples without participant identifiers were treated as separate observations.');
  if(clinical.results)methods.push('We tabulated available histology and subtype labels by group, retaining a missing category.');
  if(sensitivity)methods.push('For sensitivity analysis we fitted two independent-sample contrasts with one observed tissue per participant. We alternated groups across shuffled paired donors (seed 2026), then switched tissues for every pair. Same-group repeats used the first and last sample IDs in sorted order. Singles were unchanged. We compared each contrast to the full primary DEG list using identical thresholds and sign. Retention below 80% in the joint check flagged the list as exploratory. Only the full primary analysis fed subsequent steps.');
  if(r.runtime)methods.push('Statistical environment: '+r.runtime.split(' (')[0]+(r.software?' ('+r.software+')':'')+'.');
  heading(result,'Differential expression');
  if(overviewLabel)result.push(overviewLabel+' summarizes the analysis workflow.');
  const mainResult=mapping.oneToOne?mapping.sentence:`Among ${size(r.rows.length)} tested features, ${size(r.up)} had higher expression and ${size(r.down)} had lower expression in ${r.test} at the selected thresholds. `+mapping.sentence;
  if(selected.has('volcano')){
    const labelRows=state.volcanoLabels.filter(label=>state.renderedVolcanoLabels.includes(label.id))
      .map(label=>({...r.rows.find(row=>row.id===label.id),label:label.label}));
    const labeled=labelRows.length?' User-selected labels: '+labelRows.map(row=>row.label).join(', ')+'.':'';
    const name=figure($('volcano'),`Volcano plot for ${r.test} versus ${r.ref}. Dashed lines indicate |log2 fold change| = ${r.effect} and adjusted P = ${r.alpha}.`+labeled,'differential');
    const top=r.rows[0];
    result.push(mainResult+` Among all tested features, ${top.gene||top.id} had the smallest nominal P value (log2 fold change ${fmt(top.fc)}, FDR ${reportP(top.q)}, ${name}).`);
    if(labelRows.length) {
      methods.push('Selected features were labeled for visual inspection. When multiple probes matched a gene symbol, the probe with the lowest nominal P value was used.');
      result.push(`The user-selected features annotated in ${name} were ${labelRows.map(row=>`${row.label}${row.label===row.id||/^ENS[A-Z]*G[0-9]/i.test(row.id)?'':' ['+row.id+']'} (log2FC ${fmt(row.fc)}, adjusted P ${reportP(row.q)}; ${row.call==='up'?'higher expression':row.call==='down'?'lower expression':'below the combined significance threshold'})`).join('; ')}.`);
    }
  }
  if(!selected.has('volcano'))result.push(mainResult);
  if(sensitivity)result.push(sensitivity.result);
  if(clinical.results)result.push(clinical.results);
  if(selected.has('pca')){
    const mode=$('ellipseMode').value,description=ellipseDescription(mode);
    const ellipseMethod=mode==='mean'?' Hotelling T² confidence regions used sample covariance and the F distribution.':mode==='samples'?' Sample distribution ellipses used sample covariance and the 95th percentile of χ² with two degrees of freedom.':'';
    methods.push('Principal component analysis '+cite('pca')+' used unscaled, centered expression for up to 500 features selected by variance.'+ellipseMethod);
    const name=figure($('pca'),'Sample PCA. Each point represents a sample, colored by group.'+(description?' The '+description+' is shown where estimable.':''),'differential');
    result.push(`The first two principal components accounted for ${r.pct[0].toFixed(1)}% and ${r.pct[1].toFixed(1)}% of PCA input variance, respectively (${name}).`);
  }
  if(selected.has('heat')){
    const counts=heatText(r);
    methods.push('Row-standardized expression was displayed as a heatmap '+cite('heat')+'. Up to '+plotOptions('heat').limit+' significant features in each direction were selected by adjusted P value, breaking ties by nominal P value and retaining the best-ranked feature per unambiguous gene symbol.');
    const name=figure($('heat'),'Row-standardized expression of the top significant upregulated and downregulated features. A probe ID is retained when no unambiguous symbol is available. Colors are limited to ±'+plotOptions('heat').range+' row standard deviations.','differential');
    result.push(`The heatmap shows ${counts.up} upregulated and ${counts.down} downregulated features passing the current significance and effect-size thresholds (${name}).`);
  }
  const supplemental=addProtocolResults(state.planNotes||[],methods,result,figure,cite);
  const included=[...state.enrichments].filter(([key])=>selected.has(key)).map(([,value])=>value);
  if(included.length){
    heading(methods,'Gene-set overrepresentation');
    methods.push(`One-sided hypergeometric tests used the selected gene-set libraries distributed by Enrichr ${cite('enrichr')}. P values were BH adjusted within each library and gene-list run.`);
  }
  if(included.some(o=>!o.module))methods.push('For enrichment outside WGCNA modules, the background consisted of tested features with mapped gene symbols. Differential lists retained the probe with the lowest nominal P per gene. Lists from prior results were restricted to measured gene symbols.');
  if(included.some(o=>o.module))methods.push('For module enrichment, unique mapped symbols in the selected module were tested against all mapped genes used to construct that co-expression network.');
  const oraReferences=new Set(included.map(o=>o.library));
  for(const [keys,description,reference] of [
    [['kegg'],'KEGG pathway definitions','kegg'],
    [['bp','mf','cc'],'Gene Ontology annotations','go'],
    [['hallmark'],'Gene sets from the MSigDB Hallmark 2020 collection','hallmark']
  ])if(keys.some(key=>oraReferences.has(key)))methods.push(description+' were used '+cite(reference)+'.');
  const writeOra=(phase,title,grouper)=>{
    const entries=included.filter(phase);
    if(!entries.length)return;
    heading(result,title);
    for(const o of entries){
      const library=libraries[o.library][0],list=oraSourceLabel(o,true);
      const canvas=document.createElement('canvas');
      canvas.width=canvas.height=1440;
      canvas.dataset.figureKey='pathways';
      drawOra(o,canvas,o.alpha);
      const name=figure(canvas,`${library} overrepresentation for ${list}. Dots show −log10 adjusted P values and their sizes indicate overlap counts.`,grouper(o));
      const significant=o.terms.filter(t=>t.q<=o.alpha).sort((a,b)=>a.q-b.q);
      const leads=significant.slice(0,2).map(t=>`${t.name} (${t.overlap.length} shared genes, FDR ${reportP(t.q)})`).join(' and ');
      result.push(`${library} overrepresentation tested ${o.count} genes from ${list} against ${o.size} background genes. `+
        (significant.length?`${significant.length} terms met FDR ≤ ${o.alpha}; the leading terms were ${leads}`:`No terms met FDR ≤ ${o.alpha}`)+
        (['gsea','ppi','tf','overlap'].includes(o.direction)?'. This analysis characterizes a derived list from the same cohort':'')+` (${name}).`);
    }
  };
  const advanced=Object.fromEntries(Object.entries(state.advancedReports||{}).filter(([key])=>selected.has('advanced:'+key)));
  const writeAdvanced=(key,title,transition='')=>{
    const report=advanced[key];
    if(!report)return;
    heading(methods,title);
    methods.push(report.method+' '+cite(report.reference||key)+(report.hubRanking?' '+cite('hub'):''));
    heading(result,title);
    const label=key==='gsea'
      ? report.plots.map(plot=>figure($(plot.id),plot.caption)).join(', ')
      : figure($(key+'AdvancedPlot'),advancedNames[key][1]+'. '+report.caption,(['gsva','immune'].includes(key)||report.hubPlot)?key:undefined);
    if(report.hubPlot)figure(report.hubPlot,'Top-list membership across the six network rankings. A count of six identifies the strict intersection.',key,'hubRanking');
    if(key==='deletion'&&report.extra)figure($('deletionEnrichmentPlot'),'Overrepresentation among the top 20 genes by lost network weight.');
    if(key==='gsva'){
      figure($('gsvaHeatmap'),'Row-standardized GSVA scores for up to 15 pathways, with samples arranged by group. The color scale is clipped at ±2.','gsva');
      figure($('gsvaBoxplots'),'Raw GSVA scores for up to three pathways with the largest absolute mean differences. Points are samples, boxes show the interquartile range and whiskers extend to observations within 1.5 interquartile ranges.','gsva');
    }
    if(key==='immune'){
      if(report.figureData?.fractions)figure($('lm22All'),lm22Legend(report.figureData.testName),'immune');
      figure($('immuneHeatmap'),'Row-standardized sample-level scores for immune and stromal signatures. Missing values are shown in gray, and scores are clipped at ±2.','immune');
      figure($('immuneBoxplots'),'Raw scores for up to three signatures with the largest absolute mean differences. Points are samples, boxes show IQR and whiskers extend to observations within 1.5 IQRs.','immune');
    }
    result.push((transition?transition+' ':'')+report.summary[1].replace(/\.$/,'')+` (${label}).`);
  };
  if(personalWorkspace){
    for(const [key,report] of state.personalReports||[]){
      if(!selected.has('personal:'+key))continue;
      heading(methods,report.name);heading(result,report.name);
      for(const note of report.notes){
        const refs=(note.references||[]).filter(k=>papers[k]).map(cite).join(' ');
        if(note.methods)methods.push(note.methods+(refs?' '+refs:''));
        if(note.results)result.push(note.results);
        if(note.discussion)personalDiscussion.push(note.discussion);
      }
      for(const [i,item] of report.figures.entries())figure(item.canvas,item.caption,'personal-'+key,'personal-'+key+'-'+i);
    }
  }
  if(selected.has('qc')&&hasSampleQC()){
    methods.push(`Sample correlation quality control used pairwise ${qcReport.metric} correlations${qcReport.metric==='Spearman'?' '+cite('spearman'):''} over ${qcReport.features} variable complete features. Group-level summaries used within- and between-group medians.`);
    const name=figure($('sampleQCPlot'),'Pairwise '+qcReport.metric+' sample correlations, annotated by group.');
    result.push(`Sample correlations were reviewed across ${qcReport.rows.length} samples (${name}).`);
  }
  writeOra(o=>['all','up','down'].includes(o.direction),'Functional themes in the differential gene lists',()=>'de-ora');
  writeAdvanced('gsea','Pathway enrichment across the full ranked contrast',
    'To assess whether coordinated expression changes extended beyond the differential gene cutoff, we tested the full ranked list of mapped genes.');
  writeAdvanced('gsva','Sample-wise gene set variation analysis');
  writeAdvanced('pathwayScores','Pathway scores across individual samples',
    'Sample-level scores were used to examine the distribution underlying the group comparison.');
  writeAdvanced('immune','Immune and stromal signatures',
    'We examined immune and stromal marker programs as potential contributors to the bulk expression contrast.');
  if(selected.has('wgcna')&&state.networkResult){
    const net=state.networkResult;
    heading(methods,'Co-expression analysis');
    heading(result,'Co-expression modules and their relationship to the contrast');
    methods.push(`A signed weighted co-expression network ${cite('wgcna')} was constructed in browser-based R from ${net.total} variable features on the ${net.scale} scale. Pearson correlations were converted to signed adjacency using soft power β = ${net.power}. Average-linkage clustering of topological-overlap dissimilarity was followed by hybrid dynamic tree cutting ${cite('dynamicTree')} (minimum module size ${net.minSize}, deepSplit = 2). Module eigengenes were the first principal components of standardized module expression.`);
    const networkFigure=figure($('networkPowerPlot'),'Signed scale-free fit and mean connectivity across tested powers. The chosen power is highlighted.','wgcna');
    figure($('networkTree'),'Gene clustering dendrogram and aligned module colors. Gray denotes unassigned features.','wgcna');
    if(!$('networkTraitPanel').hidden)figure($('networkTrait'),net.tests.description,'wgcna');
    if(!$('networkHeatPanel').hidden)figure($('networkHeat'),'Module eigengene scores by sample, standardized within each displayed module.','wgcna');
    const modules=net.modules.map(([name,count])=>`${name} (n = ${count})`).join(', ');
    const trait=net.trait?.[0];
    if(trait)methods.push(net.tests.description+(net.tests.detail?' '+net.tests.detail:'')+(net.tests.clustered?' '+cite('cr2'):''));
    result.push(`WGCNA assigned ${net.total-net.unassigned} of ${net.total} features to ${net.modules.length} co-expression modules${net.samples?` across ${net.samples} samples represented in the eigengene matrix`:''}. ${net.unassigned} features were unassigned (grey). ${modules?'Module sizes were '+modules+'.':''}`+
      (trait?` ${trait[0]} had the largest absolute eigengene–group correlation (r = ${fmt(trait[1])}, n = ${trait[2]}).`:'')+
      ` (${networkFigure})`);
  }
  writeOra(o=>Boolean(o.module),'Functional annotation of co-expression modules',o=>'ora-module:'+o.module);
  if(selected.has('overlap')&&state.overlap){
    const info=state.overlapInfo;
    const source=info?.module?`the significant differential genes and WGCNA module ${info.module}`:'the two submitted gene lists';
    heading(result,'Gene-list overlap');
    methods.push(`Case-insensitive symbol matching was used to intersect ${source} after deduplication.`);
    const name=figure($('venn'),`Schematic Venn diagram of unique gene symbols in ${source}.`);
    result.push(`The intersection of ${source} comprised ${state.overlap.length} unique gene symbols${info?` from lists containing ${info.a} and ${info.b} entries, respectively`:''} (${name}).`);
  }
  writeOra(o=>o.direction==='overlap','Functional annotation of the shared genes',()=>'ora-overlap');
  writeAdvanced('ppi','Interaction network and hub prioritization',
    'We used the significant differential genes as an entry point to prioritize candidates supported by known protein associations.');
  writeOra(o=>o.direction==='ppi','Functional annotation of PPI hubs',o=>'ora:'+o.sourceLabels?.[1]);
  writeAdvanced('prediction','Internal validation of group classifiers');
  writeAdvanced('deletion','Co-expression network node deletion');
  writeAdvanced('tf','Curated transcription factor–target relationships',
    'To explore possible upstream regulation, we screened the candidate differential genes for curated TF–target links.');
  writeOra(o=>o.direction==='tf','Functional annotation of matched TF targets',o=>'ora:'+o.sourceLabels?.[1]);
  if(selected.has('expression')&&state.expressionResult){
    const e=state.expressionResult;
    heading(result,'Expression of candidate genes');
    methods.push(`Expression was summarized within the selected contrast on the ${e.scale} scale. ${e.plot?e.metric+' correlations were summarized across samples and within each group. Estimates were descriptive.':''}`);
    result.push(e.summary+(e.plot?' ('+figure($('expressionCorrelation'),'Paired sample expression, colored by group. '+(e.fit?'The line is a pooled ordinary least-squares fit.':''))+').':''));
  }
  writeOra(o=>o.direction==='gsea','Exploratory annotation of GSEA leading-edge genes',o=>'ora:'+o.sourceLabels?.[1]);
  if(selected.has('mr')&&!$('mrResult').hidden&&geneticResults.mr){
    heading(result,'Genetic association from Mendelian randomization');
    const row=geneticResults.mr.summary[1],method=row[0];
    methods.push(`Aligned SNP associations were analyzed using ${method}, with an F cutoff of ${row[9]} ${cite('mr')}.`);
    const name=figure($('mrPlot'),'Genetic effect estimates and 95% confidence intervals.','mr');
    for(const [suffix,caption] of [['Scatter','Instrument effects for exposure and outcome.'],['Funnel','Funnel plot of individual instrument estimates.'],['LeaveOneOut','Leave-one-out IVW sensitivity analysis.']])
      if(!$('mr'+suffix+'Box').hidden)figure($('mr'+suffix),caption,'mr');
    result.push(`MR included ${row[1]} instruments with an estimate of ${fmt(row[2])} (95% CI ${fmt(row[4])} to ${fmt(row[5])}, P = ${fmt(row[6])}; ${name}).`);
  }
  if(selected.has('coloc')&&!$('colocResult').hidden&&geneticResults.coloc){
    heading(result,'Regional genetic colocalization');
    const row=geneticResults.coloc.summary[5];
    methods.push(`Bayesian single-causal-variant colocalization was performed with priors p1 = ${row[4]}, p2 = ${row[5]}, and p12 = ${row[6]} ${cite('coloc')}.`);
    const name=figure($('colocPlot'),'Posterior probability for each colocalization hypothesis.','coloc');
    figure($('colocRegionPlot'),'Regional Manhattan plot showing association P values by chromosomal position in both traits for matched variants.','coloc');
    result.push(`The posterior probability for a shared signal was ${fmt(row[2])} across ${row[3]} matched variants (${name}).`);
  }
  figures.sort((a,b)=>Number(a.supplement)-Number(b.supplement));
  const figs=figurePages(figures).map(({label,panels,offset})=>{
    const text=panels.length===1&&!offset?panels[0].legend:
      panels.map(({legend},i)=>'('+figurePanelLetter(offset+i)+') '+legend).join(' ');
    return label+'. '+text;
  });
  const discussion=[...(state.planNotes||[]).flatMap(entry=>entry.discussion&&!entry.supplement?[entry.discussion]:[]),...personalDiscussion];
  if(state.tcga)discussion.push('At low or zero TPM, the choice of pseudocount can materially affect the log2(TPM + 1) contrast.');
  discussion.push(clinical.limitation);
  if(r.design.repeated)discussion.push('The differential model accounted for repeated observations. Module construction uses all available specimens. Residual dependence may affect exploratory analyses without participant-level inference.');
  if(cohort.warnings)discussion.push(cohort.warnings);
  if(example){
    discussion.push('These samples were previously described in the original cohort report '+cite('source')+'. Reanalysis of the same cohort cannot establish independent replication.');
  } else if(download&&$('customRef').value.trim()) {
    papers.custom=await lookupReference($('customRef').value.trim());
    discussion.push(`The user-supplied study ${cite('custom')} provides a starting point for contextual comparison. Review its design and reported findings before drawing conclusions about agreement.`);
  }
  const gsea=selected.has('gsea')?advanced.gsea:null;
  const gseaTop=gsea?.rows.slice(1).find(row=>row[5]<=r.alpha);
  const oraTop=included.filter(o=>['all','up','down'].includes(o.direction)).flatMap(o=>o.terms).filter(t=>t.q<=r.alpha).sort((a,b)=>a.q-b.q)[0];
  const lead=gseaTop?`${gseaTop[0]} was enriched toward the ${gseaTop[3]>0?r.test:r.ref} end of the gene ranking (NES ${fmt(gseaTop[3])})`:oraTop?`${oraTop.name} was a leading theme in the differential gene lists`:'';
  discussion.unshift('The contrast identified '+size(mapping.n)+' unique differential gene symbols. '+
    (lead?lead+'. The pathway signal summarizes coordinated expression differences within the cohort.':'These estimates describe the average contrast across the sampled tissues.'));
  if(state.source==='TCGA-BLCA'){
    discussion.push(`Prior TCGA profiling identified expression subtypes in muscle-invasive bladder cancer ${cite('blca')}. The tumor–normal contrast pools tumors without stratifying by subtype. This published TCGA analysis provides disease context and may overlap with the present samples.`);
  }
  if(included.some(o=>['gsea','ppi','tf','overlap'].includes(o.direction))){
    discussion.push(`Enrichment of derived gene lists was used for functional annotation. These lists were selected from the current data or their network results; repeated terms across such analyses should be interpreted as related observations from the same cohort.`);
  }
  if(selected.has('immune')&&advanced.immune){
    const row=advanced.immune.rows[1];
    discussion.push(`${row[0]} showed the largest absolute mean signature difference (comparison − reference = ${fmt(row[7])}). Bulk marker profiles ${cite(advanced.immune.reference)} can reflect either shifts in tissue composition or altered transcription within cell populations. Measurements that resolve cell types could distinguish these explanations.`);
  }
  if(selected.has('ppi')||selected.has('tf')||selected.has('wgcna')){
    const context=[];
    if(selected.has('wgcna'))context.push('co-expression modules '+cite('wgcna'));
    if(advanced.ppi)context.push('STRING hubs such as '+advanced.ppi.rows[1][0]+' '+cite('ppi'));
    if(advanced.tf)context.push('curated targets of '+advanced.tf.rows[1][0]+' '+cite('tf'));
    discussion.push(`We prioritized candidates using ${context.join(', ')}. These analyses are exploratory and can inform targeted follow-up in the study tissue.`);
  }
  if(selected.has('mr')||selected.has('coloc'))discussion.push('Genetic estimates address a separate question about inherited variation and depend on tissue relevance, instrument validity, and locus coverage. Their interpretation should account for differences between the genetic study populations and the expression cohort.');
  discussion.push(`The exploratory analysis did not adjust for clinical covariates or batch effects.`+
    (state.tcga&&state.tcgaProvider==='gdc'?' The GDC import sampled at most '+state.gdcCap+' samples per group; the estimates describe this subset.':'')+
    ' A separate cohort with comparable tissue and sampling is needed to assess reproducibility.');
  const title=state.tcga?'Differential transcriptomic profiles of '+r.test+' and '+r.ref+' ('+state.source+')':'Differential transcriptomic profiles of '+r.test+' and '+r.ref;
  const abstractResults=[mainResult,sensitivity?.summary||sensitivity?.result,r.flagSummary].filter(Boolean).join(' ')+' '+(state.planNotes?.find(note=>note.abstract)?.abstract||'')+(lead?' '+lead+'.':'');
  const planMethods=state.planNotes?.find(note=>note.abstractMethods)?.abstractMethods||'';
  const sections=[[title],['Abstract',`Objective. To characterize transcriptomic differences between ${r.test} and ${r.ref}.`,`Methods. We used ${engineMethod(r.method)}${r.design.repeated?' with participant effects':''}. The analysis used an adjusted P cutoff of ${r.alpha} and an absolute log2 fold-change cutoff of ${r.effect}.${planMethods}`,`Results. ${abstractResults}`,'Conclusion. This single-cohort exploratory analysis had no external validation. '+(r.modelCaution||'Independent assessment is required.')],
    ['Methods',...methods],['Results',...result],['Discussion',...discussion],...declarationSections(r,isGeo||state.tcga,Boolean(state.planNotes)),
    ...(supplemental.length?[['Supplementary analyses',...supplemental]]:[]),...(figs.length?[['Figure Legends',...figs]]:[])];
  const papersList=new Map();
  const displaySections=sections.map(lines=>lines.map(line=>{
    if(typeof line!=='string')return line;
    const text=line.replace(/\u001e([^\u001f]+)\u001f/g,(_,key)=>{
      const paper=papers[key];
      if(!paper)throw Error('Missing citation for '+key);
      if(!papersList.has(paper))papersList.set(paper,papersList.size+1);
      return '['+papersList.get(paper)+']';
    });
    return reportText(text).replace(/(P|FDR|BH) = </g,'$1 <');
  }));
  displaySections.push(['References',...Array.from(papersList,([paper,n])=>'['+n+'] '+paper)]);
  if(!download&&!plan)return docx(displaySections,figures,pageExport);
  const settings=plan?.settings||{
    source:state.source,cohort,alpha:r.alpha,effect:r.effect,ellipse:$('ellipseMode').value,
    reference:r.ref,comparison:r.test,method:r.method,version:r.version,software:r.software,
    runtime:r.runtime,release:new URLSearchParams(releaseQuery).get('v'),adjustedP:r.operator,
    volcanoLabels:state.volcanoLabels.filter(label=>state.renderedVolcanoLabels.includes(label.id)),
    plots:{heat:plotOptions('heat')}
  };
  const study={
    settings,r,selected,figures,mapping,clinical,plan:Boolean(plan),
    rows:plan?manuscriptTables(plan.tables):()=>[],
    sourceType:state.tcga?(state.tcgaProvider==='gdc'?'gdc':'xena'):isGeo?'geo':'upload',
    geoFiles:state.geoFiles,geoImport:state.geoImport,customReference:download&&$('customRef').value.trim(),
    englishNames:[r.ref,r.test].map(name=>reportText(name))
  };
  const chinese=chineseManuscript(study);
  const drafts=await docx(displaySections,figures,pageExport,chinese,study);
  if(!download)return drafts;
  if(state.result!==r||generation!==$('wordDownload').dataset.generation)return;
  showManuscriptDownloads('wordDownload',drafts,datasetFilename('manuscript.docx'));
  message('wordStatus',lng('中英文手稿已生成，两份均含所选图件。','Both drafts include the selected figures.'));
  return drafts.en;
}

const translations = new Map([
 ['PCA 椭圆类型','PCA ellipse type'],['95% 样本分布','95% sample distribution'],['95% 组均值置信区间','95% confidence region for group means'],['不显示椭圆','Hide ellipses'],

 ['TCGA 肿瘤转录组','TCGA cancer transcriptomics'],['GEO 转录组','GEO transcriptomics'],
 ['TCGA 项目编号','TCGA project ID'],['加载项目','Load project'],['更多导入方式','More import options'],
 ['LIHC 和 ESCA 使用内置全队列。其他项目按下方上限从 GDC 导入，优先保留配对。增加上限后需重新加载项目。','LIHC and ESCA use the full bundled cohorts. Other projects prioritize pairs up to the GDC limit below. Reload the project after changing the limit.'],
 ['GDC 每组样本上限','GDC samples per group (maximum)'],
 ['公开来源：UCSC Xena GDC Hub 的 STAR TPM 矩阵。加载肝癌队列，或下载其他癌种的原始 Xena 文件后导入。','Public STAR TPM matrices from the UCSC Xena GDC Hub. Load the liver cancer cohort or download and import another project’s Xena file.'],
 ['加载 TCGA-LIHC 肝癌','Load TCGA-LIHC liver cancer'],['其他 TCGA 项目','Other TCGA projects'],
 ['下载所选项目的 Xena 矩阵','Download the selected Xena matrix'],
 ['导入 Xena STAR TPM 文件','Import Xena STAR TPM file'],['导入 TCGA','Import TCGA'],

 ['差异分析图表','Differential expression'],['基因列表 A','Gene list A'],['基因列表 B','Gene list B'],['基因交并集（韦恩图）','Gene sets (Venn diagram)'],['通路富集','Pathway enrichment'],['基因表达与相关性','Expression and correlation'],['历史','History'],

 ['从样本分组、差异分析到图件与中英文手稿。','From sample grouping and differential analysis to figures and bilingual manuscripts.'],
 ['GEO 数据类型查询','GEO data type lookup'],['输入或询问一个 GSE 编号，判断数据类型和分析范围。','Ask about a GEO accession to check its data type and analysis compatibility.'],
 ['你的问题','Your question'],['查询','Check'],
 ['等待分析结果','Waiting for results'],['在左侧导入数据、确认样本分组后运行差异分析。火山图、PCA 和热图会显示在这里。','Import data, confirm groups, and run differential analysis. The volcano plot, PCA, and heatmap will appear here.'],
 ['前往数据导入','Go to data import'],

 ['我已核对样本分组和比较方向','I checked the sample groups and contrast direction'],
 ['通路富集设置','Pathway enrichment settings'],

 ['分析助手','Analysis assistant'],['用一句话设置图件或准备下一步分析。助手在当前浏览器执行内置指令。','Describe how to customize a figure or prepare the next analysis. The assistant runs built-in commands in this browser.'],
 ['你想调整什么？','What would you like to adjust?'],['发送','Send'],
 ['未置顶记录保留最近 30 天、最多 50 条。置顶记录保留到你取消置顶。只保存运行摘要与参数。','Keeps up to 50 unpinned runs from the past 30 days. Pinned runs stay until unpinned. Stores summaries and settings only.'],

 ['下一步想做什么？','What would you like to do next?'],
 ['选择要用于富集的基因集与数据库。','Choose a gene set and enrichment library.'],
 ['用于富集的基因','Genes for enrichment'],['富集数据库','Enrichment library'],
 ['前往中英文手稿','Go to manuscripts'],['查看已完成的富集','View completed enrichment runs'],
 ['选择写入初稿的结果','Choose results to include'],
 ['转录组分析工作台','Transcriptome Workbench'],['从表达矩阵到论文初稿','From expression matrix to manuscript'],
 ['比较两组基因表达，探索通路与网络，生成可编辑的中英文 Word 初稿。','Compare expression, explore pathways and export Chinese and English Word drafts.'],
 ['研究方案','Research plans'],['核对比较设置','Review comparison'],
 ['导入','Import'],['比较','Groups'],['方案','Plans'],['结果','Results'],['助手','Assistant'],['手稿','Draft'],
 ['个性化分析模块','Custom analysis modules'],['从两组比较开始','Start with a two-group comparison'],
 ['导入数据并确认分组后，运行差异分析，查看火山图、PCA 和热图。','Import data and confirm the groups, then run differential expression to view the volcano plot, PCA and heatmap.'],
 ['数据导入','Import data'],['比较设置','Comparison'],['分析结果','Results'],['中英文手稿','Manuscripts'],
 ['载入 GEO 示例','Load GEO example'],['查看数据来源','View dataset'],['或输入 GEO 编号','Or enter a GEO accession'],['从 GEO 下载','Download from GEO'],['分组元数据字段','Grouping metadata field'],
 ['导入自己的矩阵','Import your matrix'],['TSV，首列为基因或探针 ID，其余列为样本。支持已归一化 log₂ 表达值或原始整数 counts。','TSV with feature IDs in the first column and sample IDs in the remaining columns. Use normalized log₂ expression or raw integer counts.'],
 ['结果文件夹名称','Results folder name'],['同时用于下载文件名前缀。留空时使用矩阵文件名。','Also prefixes downloaded files. Leave blank to use the matrix filename.'],
 ['表达矩阵','Expression matrix'],['样本表','Sample metadata'],['UTF-8 · sample / group，可加 patient、histology、subtype、time（月）、event（死亡 1，删失 0）','UTF-8 · sample / group, optional patient, histology, subtype, time (months), event (death 1, censored 0)'],['读取文件','Read files'],
 ['导入数据后可核对样本组别。','Import data to review sample groups.'],['分析方法','Analysis method'],['参照组','Reference'],['比较组','Comparison'],
 ['FDR 阈值','FDR cutoff'],['最小 |log₂FC|','Minimum |log₂FC|'],['核对或修改样本组别','Review and edit sample groups'],
 ['按患者编号识别配对及重复样本，使用 Benjamini–Hochberg 校正。','Participant IDs determine blocking for repeated samples. P values use Benjamini–Hochberg correction.'],['运行差异分析','Run differential analysis'],
 ['完成两组比较后在这里查看图表并选择下一步。','Complete a two-group comparison to view figures and choose the next analysis.'],['样本 PCA 与表达热图','Sample PCA and heatmap'],['差异分析表','Differential expression table'],
 ['下载全部差异结果（TSV）','Download all differential results (TSV)'],['基因列表交集','Gene list intersection'],['粘贴基因符号','Paste gene symbols'],['比较交集','Find intersection'],['下载交集（TSV）','Download overlap (TSV)'],
 ['Hallmark 通路富集','Hallmark pathway enrichment'],['基于基因符号与通过差异阈值的基因，进行单侧过度代表性分析。可选全部、上调或下调。','One-sided overrepresentation analysis based on significant genes with symbols. Select all, higher, or lower expression.'],
 ['全部差异基因','All significant genes'],['上调基因','Higher expression'],['下调基因','Lower expression'],['运行富集','Run enrichment'],['下载全部通路结果（TSV）','Download all pathway results (TSV)'],
 ['中英文 Word 初稿','Chinese and English Word drafts'],['根据本次选择生成中文和英文两份 Word，均包含摘要、方法、结果、讨论、图注、参考文献及全部所选图件。','Includes Abstract, Methods, Results, Discussion, Figure Legends, and References with settings, sample counts, results, and figures from this run.'],
 ['自有数据的 Discussion 参考文献（可选）','Discussion reference for your dataset (optional)'],['生成中英文手稿','Generate both drafts'],
 ['本浏览器的分析记录','Analysis history in this browser'],['仅保留运行摘要与参数。','Stores run summaries and parameters.'],['基于浏览器计算 · 上传文件在当前页面处理','Browser-based computing · uploaded files are processed on this page']
]);
const textTranslations=[];
const walker=document.createTreeWalker(document.body,NodeFilter.SHOW_TEXT);
while(walker.nextNode()){
  const node=walker.currentNode,zh=node.nodeValue.trim();
  if(translations.has(zh)) textTranslations.push([node,node.nodeValue,node.nodeValue.replace(zh,translations.get(zh))]);
}
$('language').onclick=()=>{
  const english=document.documentElement.lang!=='en';
  document.documentElement.lang=english?'en':'zh-CN';
  document.title=english?'Transcriptome Workbench':'转录组分析工作台';
  document.querySelector('.topbar nav').setAttribute('aria-label', lng('分析步骤','Analysis steps'));
  for(const [node,zh,en] of textTranslations) node.nodeValue=english?en:zh;
  $('language').textContent=english?'中文':'English';
  if(state.samples){sampleGroups(true);$('geoGroup').options[0].textContent=lng('请选分组字段','Choose a metadata field');}
  if(state.result)renderResults();
  if($('enrichmentPanel').open)updateEnrichmentSources();
  if(state.ora){options('oraHistory',[...state.enrichments].map(([k,o])=>[k,enrichmentLabel(o)]),state.ora.key);renderOra();}
  renderWordChoices();
  renderHistory();
};
renderHistory();
