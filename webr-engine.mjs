let engine, programs, initializing;
const repos = ['https://bioc.r-universe.dev', 'https://repo.r-wasm.org'];
const installed = new Set();

async function initialize() {
  const {WebR, ChannelType} = await import('./webr/webr.mjs');
  // A transient failure in the worker's shared libraries can leave init pending.
  // Retry only startup. An analysis that has started must never run twice.
  for (let attempt=0;attempt<2;attempt++) {
    const candidate = new WebR({baseUrl: new URL('./webr/', import.meta.url).href, channelType: ChannelType.PostMessage});
    let timer;
    try {
      const timeout=new Promise((_,reject)=>{
        timer=setTimeout(()=>reject(Error('R runtime download timed out. Please check the network and retry.')),90000);
      });
      await Promise.race([candidate.init(),timeout]);
      engine = candidate;
      return engine;
    } catch (error) {
      try { Promise.resolve(candidate.close()).catch(()=>{}); } catch {}
      if (attempt) throw error;
    } finally {
      clearTimeout(timer);
    }
  }
}

async function ready() {
  if (engine) return engine;
  initializing ??= initialize().finally(()=>{initializing=null});
  return initializing;
}

const bundled={limma:['statmod','limma'],dynamicTreeCut:['dynamicTreeCut'],e1071:['class','proxy','e1071']};
let bundledPlanIndex;
async function installPlanBinary(r,name,index){
  if(installed.has(name))return;
  for(const dependency of index[name].dependencies)await installPlanBinary(r,dependency,index);
  const response=await fetch('r-packages/plan/'+name+'.tgz');
  if(!response.ok)throw Error('Bundled R package unavailable: '+name);
  await r.FS.writeFile('/tmp/plan-package.tgz',new Uint8Array(await response.arrayBuffer()));
  await r.evalRVoid('dir.create("/plan-library",showWarnings=FALSE); .libPaths(c("/plan-library",.libPaths())); untar("/tmp/plan-package.tgz",exdir="/plan-library",tar="internal"); unlink("/tmp/plan-package.tgz")');
  await requirePlanPackage(r,name);
  installed.add(name);
}
async function requirePlanPackage(r,name){
  try{await r.evalRVoid(`loadNamespace("${name}")`);}
  catch(error){throw Error(`R package ${name} could not load: ${error.message}`);}
}
async function packageReady(r,name){
  if(installed.has(name))return;
  if(bundled[name]) {
    for(const dependency of bundled[name]) {
      const file=await fetch('r-packages/'+dependency+'.tgz');
      if(!file.ok)throw Error('R package archive unavailable: '+dependency);
      await r.FS.writeFile('/tmp/'+dependency+'.tgz',new Uint8Array(await file.arrayBuffer()));
      await r.evalRVoid(`untar("/tmp/${dependency}.tgz",exdir=.libPaths()[1],tar="internal"); unlink("/tmp/${dependency}.tgz")`);
    }
  }else{
    bundledPlanIndex??=fetch('r-packages/plan/index.json').then(response=>{
      if(!response.ok)throw Error('Bundled package index unavailable');
      return response.json();
    }).catch(error=>{bundledPlanIndex=null;throw error;});
    const index=await bundledPlanIndex;
    if(index[name])return installPlanBinary(r,name,index);
    await r.installPackages([name],{repos});
  }
  try{
    await requirePlanPackage(r,name);
  }catch(error){
    // The installer may have skipped a dependency unavailable as a compatible binary.
    // Preserve the original namespace error, including the dependency's name.
    throw Error(error.message+'; check the WebR-compatible binary repository and required dependencies.');
  }
  installed.add(name);
}

export async function analysisVersions(method,completed){
  const r=await ready();
  const packages=method==='DESeq2'?['DESeq2']:['limma'];
  if(completed.includes('Immune composition'))packages.push('e1071');
  if(completed.includes('WGCNA module ∩ DEG')||completed.includes('Internal cross-validation'))packages.push('dynamicTreeCut');
  if(completed.some(key=>key.toLowerCase().includes('consensus')))packages.push('ConsensusClusterPlus');
  const list=packages.map(pkg=>'"'+pkg+'"').join(',');
  return r.evalRString('paste(vapply(intersect(loadedNamespaces(), c('+list+')),function(pkg) paste(pkg, as.character(utils::packageVersion(pkg))), character(1)),collapse=", ")');
}

export async function checkAnalysisPackages(names) {
  const r=await ready();
  const reports=[];
  for(const name of names){
    if(!['limma','dynamicTreeCut','e1071','ConsensusClusterPlus','cluster','survival','glmnet','DESeq2'].includes(name))continue;
    try{
      await packageReady(r,name);
      const version=await r.evalRString(`as.character(utils::packageVersion("${name}"))`);
      reports.push({name,ready:true,version});
    }catch(error){
      reports.push({name,ready:false,error:error.message});
    }
  }
  return reports;
}

// Keep the primary and two sensitivity fits in this tab when changing plans.
// Matrix content, order, participant blocks, annotation and cutoffs must all match.
const recentFits=new Map();
export async function runR(input, group, method, alpha, effect, keys, strict=false, participants=null, cacheFit=true, includeVisual=true) {
  const encoder = new TextEncoder();
  const training=typeof input!=='string';
  if(training&&(cacheFit||includeVisual||!(input.values instanceof Uint8Array)))throw Error('Invalid training matrix');
  const expression=encoder.encode(training?input.names:input);
  let inputKey;
  if(cacheFit&&globalThis.crypto?.subtle){
    const hash=async bytes=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes))).join('.');
    inputKey=JSON.stringify([await hash(expression),group,method,alpha,effect,strict,participants,includeVisual,await hash(encoder.encode(keys))]);
    if(recentFits.has(inputKey))return recentFits.get(inputKey);
  }
  const r = await ready();
  try{
    await packageReady(r, method === 'voom' ? 'limma' : method);
  }catch(error){
    if(method!=='DESeq2')throw error;
    const issue=new Error('DESeq2 dependency unavailable: '+error.message);
    issue.environment='DESeq2';
    throw issue;
  }
  if (!programs) {
    const response = await fetch('engine.R'+new URL(import.meta.url).search);
    if (!response.ok) throw Error('R script unavailable');
    programs = await response.text();
  }
  const write = (name, value) => r.FS.writeFile('/tmp/' + name, encoder.encode(value));
  await r.FS.writeFile('/tmp/expression.tsv',expression);
  await write('indices.tsv', group.join('\n'));
  await r.evalRVoid('unlink("/tmp/participants.tsv")');
  if(participants)await write('participants.tsv',participants.join(' '));
  await write('heat-settings.txt', alpha+' '+effect+' '+Number(strict));
  await write('heat-keys.tsv', keys);
  if (!includeVisual) await write('fit-only.flag', 'yes');
  else await r.evalRVoid('unlink("/tmp/fit-only.flag")');
  if (method === 'DESeq2') await write('deseq.flag', 'yes');
  else await r.evalRVoid('unlink("/tmp/deseq.flag")');
  if (method === 'voom') await write('voom.flag', 'yes');
  else await r.evalRVoid('unlink("/tmp/voom.flag")');
  try {
    if(training)await r.FS.writeFile('/tmp/training.bin',input.values);
    await r.evalRVoid(`local({binary_training <- ${training?'TRUE':'FALSE'}\n${programs}})`);
    const read = async name => new TextDecoder().decode(await r.FS.readFile('/tmp/' + name)).trim();
    const fit={fitInfo:await read('design.txt'),deseqLocal:method==='voom'?await r.evalRBoolean('requireNamespace("DESeq2",quietly=TRUE)'):null,runtime:await r.evalRString('R.version.string'), results: await read('de.tsv'), pca: includeVisual?await read('pca.tsv'):'', heat: includeVisual?await read('heat.tsv'):'', pct: includeVisual?await read('pct.txt'):'', version: await read('version.txt')};
    if(inputKey){
      if(recentFits.size===3)recentFits.delete(recentFits.keys().next().value);
      recentFits.set(inputKey,fit);
    }
    return fit;
  } finally {
    await r.evalRVoid('unlink(file.path("/tmp", c("expression.tsv","training.bin","indices.tsv","heat-settings.txt","heat-keys.tsv","participants.tsv","design.txt","de.tsv","pca.tsv","heat.tsv","pct.txt","version.txt","deseq.flag","voom.flag","fit-only.flag"))); invisible(gc(full=TRUE))');
  }
}

export async function runNetwork(tsv,power,minSize,labels=null,fit=.85){
  const r=await ready();
  await packageReady(r,'dynamicTreeCut');
  const program=await fetch('wgcna-online.R');
  if(!program.ok)throw Error('Network analysis script unavailable.');
  const encoder=new TextEncoder(),decoder=new TextDecoder();
  const names=['wb-network-input.tsv','wb-network-settings.txt','wb-network-modules.tsv','wb-network-eigengenes.tsv','wb-network-power.tsv','wb-network-tree.tsv','wb-network-order.tsv'];
  if(labels)names.push('wb-network-labels.txt','wb-network-membership.tsv','wb-network-traits.tsv');
  const write=(name,value)=>r.FS.writeFile('/tmp/'+name,encoder.encode(value));
  try{
    await write(names[0],tsv);
    await write(names[1],power+' '+minSize+' '+fit);
    if(labels)await write(names[7],labels.join('\n'));
    const script=await program.text();
    await r.evalRVoid(script);
    const version=await r.evalRString('paste(R.version.string, "dynamicTreeCut", as.character(packageVersion("dynamicTreeCut")))');
    const read=async name=>decoder.decode(await r.FS.readFile('/tmp/'+name));
    const powerTable=await read(names[4]);
    const exists=name=>r.evalRBoolean('file.exists("/tmp/'+name+'")');
    if(labels&&!await exists(names[2]))return {power:powerTable,version};
    const files={power:powerTable,version,modules:await read(names[2]),eigengenes:await read(names[3]),tree:await read(names[5]),order:await read(names[6])};
    if(labels&&await exists(names[8])){
      files.membership=await read(names[8]);
      files.traits=await read(names[9]);
    }
    return files;
  }finally{
    await r.evalRVoid('unlink(file.path("/tmp", c('+names.map(n=>JSON.stringify(n)).join(',')+'))); invisible(gc(full=TRUE))');
  }
}

export async function compareScores(scores, nReference) {
  const r = await ready();
  const values = scores.map(row => Array.from(row, value => Number.isFinite(value) ? String(value) : 'NA').join('\t')).join('\n');
  await r.FS.writeFile('/tmp/group-scores.tsv', new TextEncoder().encode(values));
  try {
    await r.evalRVoid(`local({
      x <- as.matrix(read.table("/tmp/group-scores.tsv", sep="\\t"))
      j <- seq_len(${nReference})
      p <- apply(x, 1, function(v) {
        if (length(unique(v[is.finite(v)])) < 2L) return(1)
        a <- v[j]
        b <- v[-j]
        a <- a[is.finite(a)]
        b <- b[is.finite(b)]
        if (!length(a) || !length(b)) return(NA_real_)
        test <- wilcox.test(a, b, exact=FALSE)
        if (!is.finite(test$p.value) || test$p.value > 1e-8) return(test$p.value)
        # Re-evaluate the small tail directly to avoid subtracting two nearly equal doubles.
        n1 <- length(a)
        n2 <- length(b)
        n <- n1 + n2
        ties <- as.numeric(table(rank(c(a,b))))
        variance <- n1*n2/12 * (n + 1 - sum(ties^3 - ties)/(n*(n-1)))
        if (variance <= 0) return(1)
        z <- max(0, abs(unname(test$statistic) - n1*n2/2) - 0.5)/sqrt(variance)
        2*pnorm(-z)
      })
      writeLines(format(p, digits=16, scientific=TRUE), "/tmp/group-score-p.txt")
    })`);
    return new TextDecoder().decode(await r.FS.readFile('/tmp/group-score-p.txt')).trim().split(/\s+/).map(Number);
  } finally {
    await r.evalRVoid('unlink(c("/tmp/group-scores.tsv", "/tmp/group-score-p.txt"))');
  }
}

export async function immuneSvr(rows, nTypes) {
  const r = await ready();
  await packageReady(r, 'e1071');
  await r.FS.writeFile('/tmp/lm22-input.tsv', new TextEncoder().encode(rows.map(row=>row.join('\t')).join('\n')));
  try {
    await r.evalRVoid(`local({
      x <- as.matrix(read.table("/tmp/lm22-input.tsv", sep="\\t"))
      j <- seq_len(${nTypes})
      s <- x[, j, drop=FALSE]
      s <- (s - mean(s)) / sd(as.vector(s))
      fit <- function(y) {
        if (!is.finite(sd(y)) || sd(y) == 0) stop("Sample has no variation across matched LM22 genes.")
        y <- as.numeric(scale(y))
        candidates <- lapply(c(.25, .50, .75), function(nu) {
          m <- e1071::svm(s, y, type="nu-regression", kernel="linear", nu=nu, scale=FALSE)
          w <- pmax(as.numeric(crossprod(m$coefs, m$SV)), 0)
          if (sum(w) <= 0) return(c(rep(NA_real_, ncol(s)), Inf))
          w <- w/sum(w)
          c(w, sqrt(mean((y - drop(s %*% w))^2)))
        })
        best <- candidates[[which.min(vapply(candidates, tail, numeric(1), n=1L))]]
        if (any(!is.finite(best))) stop("No positive LM22 mixture could be estimated for a sample.")
        best
      }
      result <- t(apply(x[, -j, drop=FALSE], 2, fit))
      write.table(result, "/tmp/lm22-result.tsv", sep="\\t", col.names=FALSE, row.names=FALSE)
    })`);
    return new TextDecoder().decode(await r.FS.readFile('/tmp/lm22-result.tsv')).trim().split('\n').map(line=>line.split('\t').map(Number));
  } finally {
    await r.evalRVoid('unlink(c("/tmp/lm22-input.tsv", "/tmp/lm22-result.tsv"))');
  }
}

export async function fitModel2Pathways(rows, groups, pathways, algorithm="gsva") {
  const r=await ready();
  await packageReady(r,'limma');
  await packageReady(r,'GSVA');
  const enc=new TextEncoder(),dec=new TextDecoder();
  const names=['m2-expression.tsv','m2-pathways.tsv','m2-groups.txt','m2-matrix.tsv','m2-stat.tsv','m2-versions.tsv'];
  const write=(index,body)=>r.FS.writeFile('/tmp/'+names[index],enc.encode(body));
  try{
    await write(0,rows);
    await write(1,pathways);
    await write(2,groups.join('\n'));
    await r.evalRVoid(`local({
      x <- utils::read.delim("/tmp/m2-expression.tsv", row.names=1, check.names=FALSE, quote="", comment.char="")
      s <- utils::read.delim("/tmp/m2-pathways.tsv", header=FALSE, quote="", comment.char="")
      sets <- split(s[[2]],s[[1]])
      g <- factor(scan("/tmp/m2-groups.txt",quiet=TRUE),levels=c(0,1))
      parameter <- ${algorithm==="ssgsea"?'GSVA::ssgseaParam(as.matrix(x),sets,minSize=5,maxSize=500)':'GSVA::gsvaParam(as.matrix(x),sets,kcdf="none",minSize=10,maxSize=500)'}
      a <- GSVA::gsva(parameter,verbose=FALSE)
      a <- a[apply(a,1,function(y) all(is.finite(y)) && length(unique(y))>1),,drop=FALSE]
      stopifnot(nrow(a)>=2)
      fit <- limma::eBayes(limma::lmFit(a,stats::model.matrix(~g)))
      tab <- limma::topTable(fit,coef=2,number=Inf,sort.by="none",adjust.method="BH")
      utils::write.table(data.frame(pathway=rownames(a),a,check.names=FALSE),"/tmp/m2-matrix.tsv",sep="\t",row.names=FALSE,quote=FALSE)
      utils::write.table(data.frame(pathway=rownames(tab),delta=tab$logFC,p=tab$P.Value,q=tab$adj.P.Val),
        "/tmp/m2-stat.tsv",sep="\t",row.names=FALSE,quote=FALSE)
      writeLines(c(as.character(utils::packageVersion("GSVA")),as.character(utils::packageVersion("limma"))),"/tmp/m2-versions.tsv")
    })`);
    return await Promise.all(names.slice(3).map(async name=>dec.decode(await r.FS.readFile('/tmp/'+name)).trim()));
  }finally{await r.evalRVoid(`unlink(file.path("/tmp", c(${names.map(n=>JSON.stringify(n)).join(',')})))`);}
}

export async function model3Spearman(pairs){
  if(!pairs.length)return [];
  const r=await ready();
  const input=pairs.flatMap(([x,y],i)=>x.map((value,j)=>[i,value,y[j]].join('\t'))).join('\n');
  await r.FS.writeFile('/tmp/model3-pairs.tsv',new TextEncoder().encode(input+'\n'));
  try{
    await r.evalRVoid(`local({
      d <- utils::read.delim("/tmp/model3-pairs.tsv",header=FALSE)
      ids <- sort(unique(d[[1]]))
      tab <- t(vapply(ids,function(i){
        x <- d[d[[1]]==i,]
        v <- suppressWarnings(stats::cor.test(x[[2]],x[[3]],method="spearman",exact=FALSE))
        c(unname(v$estimate),v$p.value)
      },numeric(2)))
      utils::write.table(tab,"/tmp/model3-r.tsv",sep="\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
    })`);
    return new TextDecoder().decode(await r.FS.readFile('/tmp/model3-r.tsv')).trim().split('\n').map(line=>line.split('\t').map(Number));
  }finally{await r.evalRVoid('unlink(c("/tmp/model3-pairs.tsv","/tmp/model3-r.tsv"))');}
}

export async function planDiagnostic(tsv){
  const r=await ready();
  await packageReady(r,'glmnet');
  await r.FS.writeFile('/tmp/plan-logistic.tsv',new TextEncoder().encode(tsv));
  const names=['plan-logistic.tsv','plan-diagnostic-scores.tsv','plan-diagnostic-coef.tsv','plan-diagnostic-meta.tsv'];
  try{
    await r.evalRVoid(`local({
      d <- utils::read.delim("/tmp/plan-logistic.tsv",check.names=FALSE)
      tr <- d$split=="train"
      y <- d$label
      x <- as.matrix(d[,seq.int(4,ncol(d)),drop=FALSE])
      s <- apply(x[tr,,drop=FALSE],2,stats::sd)
      x <- x[,is.finite(s)&s>0,drop=FALSE]
      stopifnot(ncol(x)>=3)
      x <- scale(x,center=colMeans(x[tr,,drop=FALSE]),scale=apply(x[tr,,drop=FALSE],2,stats::sd))
      set.seed(2026)
      f <- integer(sum(tr))
      for(cl in 0:1){
        j <- which(y[tr]==cl)
        f[j] <- sample(rep(1:5,length.out=length(j)))
      }
      cv <- glmnet::cv.glmnet(x[tr,,drop=FALSE],y[tr],family="binomial",foldid=f,type.measure="deviance",standardize=FALSE)
      s <- "lambda.1se"
      active <- function(s){
        b <- as.matrix(stats::coef(cv,s=s))[-1,1]
        names(sort(abs(b[b!=0]),decreasing=TRUE))
      }
      genes <- active(s)
      if(length(genes)<3){s <- "lambda.min"; genes <- active(s)}
      if(length(genes)<3)stop("LASSO selected fewer than three genes at either lambda")
      genes <- head(genes,5)
      z <- x[,genes,drop=FALSE]
      colnames(z) <- paste0("g",seq_along(genes))
      fit <- stats::glm(y ~ .,data=data.frame(y=y[tr],z[tr,,drop=FALSE]),family=stats::binomial())
      if(!fit$converged || any(!is.finite(stats::coef(fit))) || any(abs(stats::coef(fit))>25))stop("Multivariable model unstable or separated")
      pr <- stats::predict(fit,newdata=data.frame(z),type="response")
      singles <- vapply(seq_along(genes),function(i){
        v <- z[,i]
        direction <- sign(mean(v[tr&y==1])-mean(v[tr&y==0]))
        v*direction
      },numeric(nrow(d)))
      colnames(singles) <- genes
      utils::write.table(data.frame(d[,1:3],combined=pr,singles,check.names=FALSE),"/tmp/plan-diagnostic-scores.tsv",sep="\t",row.names=FALSE,quote=FALSE)
      utils::write.table(data.frame(gene=c("Intercept",genes),beta=unname(stats::coef(fit))),"/tmp/plan-diagnostic-coef.tsv",sep="\t",row.names=FALSE,quote=FALSE)
      writeLines(c(s,as.character(cv[[s]]),as.character(utils::packageVersion("glmnet"))),"/tmp/plan-diagnostic-meta.tsv")
    })`);
    return await Promise.all(names.slice(1).map(async name=>new TextDecoder().decode(await r.FS.readFile('/tmp/'+name)).trim()));
  }finally{await r.evalRVoid(`unlink(file.path("/tmp",c(${names.map(n=>JSON.stringify(n)).join(',')})))`);}
}

const planIpcwR=`
  ipcw <- function(time,event,score,tau){
    cases <- which(time<=tau & event==1)
    controls <- which(time>tau)
    if(!length(cases)||!length(controls))return(NULL)
    cen <- survival::survfit(survival::Surv(time,1-event)~1)
    before <- function(t) {
      at <- which(cen$time<t)
      if(!length(at)) 1 else cen$surv[tail(at,1)]
    }
    at <- which(cen$time<=tau)
    g <- if(!length(at)) 1 else cen$surv[tail(at,1)]
    weights <- vapply(time[cases],before,numeric(1))
    if(g<=0||any(weights<=0))return(NULL)
    weights <- 1/weights
    thresholds <- c(Inf,sort(unique(c(score[cases],score[controls])),decreasing=TRUE),-Inf)
    fp <- vapply(thresholds,function(p)mean(score[controls]>=p),numeric(1))
    tp <- vapply(thresholds,function(p)sum(weights[score[cases]>=p])/sum(weights),numeric(1))
    auc <- sum(diff(fp)*(head(tp,-1)+tail(tp,-1))/2)
    list(FPR=fp,TPR=tp,AUC=auc)
  }
`;

export async function planCox(tsv,timePoint,minHubs=2){
  const r=await ready();
  for(const pkg of ['survival','glmnet'])await packageReady(r,pkg);
  const names=['plan-cox-input.tsv','plan-cox-coef.tsv','plan-cox-scores.tsv','plan-cox-meta.tsv','plan-cox-km.tsv','plan-cox-roc.tsv','plan-cox-screen.tsv'];
  await r.FS.writeFile('/tmp/'+names[0],new TextEncoder().encode(tsv));
  try{
    await r.evalRVoid(`local({
      ${planIpcwR}
      d <- utils::read.delim("/tmp/plan-cox-input.tsv",check.names=FALSE)
      tau <- ${Number(timePoint)}
      minimum <- ${Number(minHubs)}
      train <- d$split=="train"
      t <- d$time
      event <- d$status
      if(sum(event[train])<10 || sum(event[!train])<3)stop("At least 10 training and 3 holdout events are required")
      y <- survival::Surv(t[train],event[train])
      x <- as.matrix(d[,seq.int(5,ncol(d)),drop=FALSE])
      s <- apply(x[train,,drop=FALSE],2,stats::sd)
      x <- x[,is.finite(s)&s>0,drop=FALSE]
      if(ncol(x)<2)stop("Too few nonconstant predictors")
      centers <- colMeans(x[train,,drop=FALSE])
      scales <- apply(x[train,,drop=FALSE],2,stats::sd)
      x <- scale(x,center=centers,scale=scales)
      u <- apply(x[train,,drop=FALSE],2,function(v)tryCatch(summary(survival::coxph(y~v))$coefficients[1,5],error=function(e)NA_real_))
      uq <- p.adjust(u,"BH")
      utils::write.table(data.frame(gene=names(u),p=u,padj=uq),"/tmp/plan-cox-screen.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      x <- x[,is.finite(uq)&uq<.05,drop=FALSE]
      if(ncol(x)<2)stop("Fewer than two candidates passed training-only univariate Cox BH FDR")
      set.seed(2026)
      f <- integer(sum(train))
      for(cl in 0:1){
        j <- which(event[train]==cl)
        f[j] <- sample(rep(1:5,length.out=length(j)))
      }
      fit <- glmnet::cv.glmnet(x[train,,drop=FALSE],y,family="cox",foldid=f,standardize=FALSE)
      active <- function(lambda){
        b <- as.matrix(stats::coef(fit,s=lambda))[,1]
        names(sort(abs(b[b!=0]),decreasing=TRUE))
      }
      rule <- "lambda.1se"
      g <- active(rule)
      if(length(g)<minimum){rule <- "lambda.min";g <- active(rule)}
      if(length(g)<minimum)stop("LASSO retained fewer than the required candidate count")
      g <- head(g,min(5,floor(sum(event[train])/5)))
      if(length(g)<minimum)stop("Too few training events for the required number of hub genes")
      z <- x[,g,drop=FALSE]
      colnames(z) <- paste0("g",seq_along(g))
      full <- survival::coxph(y~.,data=data.frame(z[train,,drop=FALSE]))
      b <- stats::coef(full)
      if(any(!is.finite(b))||any(abs(b)>25))stop("Multivariable Cox was unstable")
      risk <- drop(z %*% b)
      cutoff <- stats::median(risk[train])
      label <- factor(ifelse(risk>cutoff,"high","low"),levels=c("low","high"))
      group <- unique(d$split)
      allRows <- lapply(group,function(part){
        k <- d$split==part
        subset <- data.frame(time=t[k],event=event[k],score=risk[k],group=label[k])
        conc <- survival::concordance(survival::Surv(time,event)~score,data=subset,reverse=TRUE)$concordance
        km <- summary(survival::survfit(survival::Surv(time,event)~group,data=subset),censored=TRUE)
        curve <- data.frame(split=part,risk=sub("^.*=","",km$strata),time=km$time,survival=km$surv)
        roc <- ipcw(t[k],event[k],risk[k],tau)
        auc <- if(is.null(roc)) NA_real_ else roc$AUC
        rocRows <- if(is.null(roc)) NULL else data.frame(split=part,FPR=roc$FPR,TPR=roc$TPR)
        list(curve=curve,roc=rocRows,meta=data.frame(split=part,n=sum(k),events=sum(event[k]),C_index=conc,time_AUC=auc))
      })
      utils::write.table(do.call(rbind,lapply(allRows,function(row) row$curve)),"/tmp/plan-cox-km.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      rocs <- do.call(rbind,lapply(allRows,function(row) row$roc))
      if(is.null(rocs))rocs <- data.frame(split=character(),FPR=numeric(),TPR=numeric())
      utils::write.table(rocs,"/tmp/plan-cox-roc.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      utils::write.table(do.call(rbind,lapply(allRows,function(row) row$meta)),"/tmp/plan-cox-meta.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      utils::write.table(data.frame(gene=g,beta=unname(b),lambda=fit[[rule]],rule=rule,train_cutoff=cutoff,center=unname(centers[g]),scale=unname(scales[g])),"/tmp/plan-cox-coef.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      utils::write.table(data.frame(d[,1:4],RiskScore=risk,risk_group=label),"/tmp/plan-cox-scores.tsv",sep="\t",quote=FALSE,row.names=FALSE)
    })`);
    return await Promise.all(names.slice(1).map(async name=>new TextDecoder().decode(await r.FS.readFile('/tmp/'+name)).trim()));
  }finally{await r.evalRVoid(`unlink(file.path("/tmp", c(${names.map(n=>JSON.stringify(n)).join(',')})))`);}
}

export async function planConsensus(tsv,repeats=100,maxGroups=6,algorithm='hc',checkExpression=false) {
  if(!['km','hc'].includes(algorithm))throw Error('Invalid consensus clustering algorithm.');
  if(!Number.isInteger(repeats)||repeats<50||repeats>1000||!Number.isInteger(maxGroups)||maxGroups<2||maxGroups>9)throw Error('Invalid consensus parameters.');
  const r=await ready();
  await packageReady(r,'ConsensusClusterPlus');
  await packageReady(r,'cluster');
  const names=['plan-consensus.tsv','plan-clusters.tsv','plan-cluster-metrics.tsv','plan-cluster-hubs.tsv','plan-consensus-matrix.tsv','plan-consensus-order.tsv'];
  await r.FS.writeFile('/tmp/'+names[0],new TextEncoder().encode(tsv));
  try{
    await r.evalRVoid(`local({
      x <- as.matrix(utils::read.delim("/tmp/plan-consensus.tsv",row.names=1,check.names=FALSE))
      stopifnot(nrow(x)>=5,ncol(x)>=15)
      x <- t(scale(t(x)))
      grDevices::pdf(NULL)
      on.exit(grDevices::dev.off(),add=TRUE)
      result <- ConsensusClusterPlus::ConsensusClusterPlus(x,maxK=min(${maxGroups}L,floor(ncol(x)/5)),reps=${repeats},
        pItem=.8,pFeature=1,clusterAlg="${algorithm}",distance="euclidean",innerLinkage="ward.D2",finalLinkage="ward.D2",seed=2026,plot=NULL,writeTable=FALSE,verbose=FALSE)
      ks <- seq.int(2,length(result))
      stats <- do.call(rbind,lapply(ks,function(k){
        m <- result[[k]]$consensusMatrix
        g <- result[[k]]$consensusClass
        v <- m[upper.tri(m)]
        s <- if(length(unique(g))==k && min(table(g))>=3)mean(cluster::silhouette(g,stats::as.dist(1-m))[,3]) else NA_real_
        data.frame(k=k,silhouette=s,PAC=mean(v>.1&v<.9))
      }))
      eligible <- stats[is.finite(stats$silhouette),,drop=FALSE]
      if(!nrow(eligible))stop("No candidate clustering had at least three members per subtype")
      k <- eligible$k[order(-eligible$silhouette,eligible$PAC,eligible$k)[1]]
      g <- result[[k]]$consensusClass
      # This independent distance metric describes separation, not the criterion for selecting K.
      if (${checkExpression?'TRUE':'FALSE'}) {
        expression_dist <- stats::dist(t(x))
        stats$expression_silhouette <- vapply(ks, function(candidate) {
          ids <- result[[candidate]]$consensusClass
          if (length(unique(ids)) != candidate || min(table(ids)) < 3L) return(NA_real_)
          mean(cluster::silhouette(ids, expression_dist)[,3])
        }, numeric(1))
      }
      writeLines(apply(result[[k]]$consensusMatrix,1L,function(x)paste(round(x,6),collapse="\\t")),"/tmp/plan-consensus-matrix.tsv")
      writeLines(as.character(result[[k]]$consensusTree$order),"/tmp/plan-consensus-order.tsv")
      delta <- apply(x,1,function(y)diff(range(tapply(y,g,mean))))
      utils::write.table(data.frame(sample=colnames(x),subtype=g),"/tmp/plan-clusters.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      stats$selected <- stats$k==k
      utils::write.table(stats,"/tmp/plan-cluster-metrics.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      utils::write.table(data.frame(gene=names(delta),subtype_range=delta),"/tmp/plan-cluster-hubs.tsv",sep="\t",quote=FALSE,row.names=FALSE)
    })`);
    return await Promise.all(names.slice(1).map(async name=>new TextDecoder().decode(await r.FS.readFile('/tmp/'+name)).trim()));
  }finally{await r.evalRVoid(`unlink(file.path("/tmp", c(${names.map(n=>JSON.stringify(n)).join(',')})))`);}
}

export async function planExternalCox(tsv,timePoint){
  const r=await ready();
  for(const pkg of ['survival'])await packageReady(r,pkg);
  const names=['ext-cox-input.tsv','ext-cox-meta.tsv','ext-cox-km.tsv','ext-cox-roc.tsv'];
  await r.FS.writeFile('/tmp/'+names[0],new TextEncoder().encode(tsv));
  try{
    await r.evalRVoid(`local({
      ${planIpcwR}
      d <- utils::read.delim("/tmp/ext-cox-input.tsv",check.names=FALSE)
      tau <- ${Number(timePoint)}
      stopifnot(sum(d$event)>=3,nrow(d)>=6,length(unique(d$risk))>1)
      concordance <- survival::concordance(survival::Surv(time,event)~score,data=d,reverse=TRUE)$concordance
      km <- summary(survival::survfit(survival::Surv(time,event)~risk,data=d),censored=TRUE)
      tab <- data.frame(risk=sub("^.*=","",km$strata),time=km$time,survival=km$surv)
      roc <- ipcw(d$time,d$event,d$score,tau)
      out <- if(is.null(roc)) data.frame(FPR=numeric(),TPR=numeric()) else data.frame(FPR=roc$FPR,TPR=roc$TPR)
      effects <- vapply(d[setdiff(colnames(d),c("sample","time","event","score","risk"))],function(v)
        tryCatch(unname(stats::coef(survival::coxph(survival::Surv(d$time,d$event)~v))[1]),error=function(e) NA_real_),numeric(1))
      meta <- data.frame(gene=names(effects),external_univariate_beta=effects,n=nrow(d),events=sum(d$event),C_index=concordance,time_AUC=if(is.null(roc))NA_real_ else tail(roc$AUC,1))
      utils::write.table(meta,"/tmp/ext-cox-meta.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      utils::write.table(tab,"/tmp/ext-cox-km.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      utils::write.table(out,"/tmp/ext-cox-roc.tsv",sep="\t",quote=FALSE,row.names=FALSE)
    })`);
    return await Promise.all(names.slice(1).map(async name=>new TextDecoder().decode(await r.FS.readFile('/tmp/'+name)).trim()));
  }finally{await r.evalRVoid(`unlink(file.path("/tmp", c(${names.map(n=>JSON.stringify(n)).join(',')})))`);}
}

export async function planFiveModels(tsv,top,xgbRanking=[]){
  const r=await ready();
  for(const pkg of ['glmnet','kernlab','Boruta','randomForest'])await packageReady(r,pkg);
  const paths=['five-train.tsv','five-ranks.tsv','five-coefs.tsv','five-meta.tsv','five-xgb.tsv'];
  await r.FS.writeFile('/tmp/'+paths[0],new TextEncoder().encode(tsv));
  await r.FS.writeFile('/tmp/'+paths[4],new TextEncoder().encode(xgbRanking.join('\n')));
  try{
    await r.evalRVoid(`local({
      d <- utils::read.delim("/tmp/five-train.tsv",check.names=FALSE)
      y <- factor(d$label,levels=c(0,1))
      x <- as.matrix(d[,seq.int(2,ncol(d)),drop=FALSE])
      s <- apply(x,2,stats::sd)
      x <- x[,is.finite(s)&s>0,drop=FALSE]
      stopifnot(ncol(x)>=3,all(table(y)>=5))
      centers <- colMeans(x)
      scales <- apply(x,2,stats::sd)
      x <- scale(x,center=centers,scale=scales)
      genes <- colnames(x)
      ids <- paste0("feature",seq_along(genes))
      colnames(x) <- ids
      y01 <- as.integer(y)-1L
      set.seed(2026)
      f <- integer(length(y))
      for(cl in levels(y)){
        j <- which(y==cl)
        f[j] <- sample(rep(1:5,length.out=length(j)))
      }
      cv <- glmnet::cv.glmnet(x,y01,family="binomial",foldid=f,standardize=FALSE,type.measure="deviance")
      co <- as.matrix(stats::coef(cv,s="lambda.min"))[-1,1]
      top <- min(${Number(top)},length(ids))
      pick <- function(v) head(names(sort(v,decreasing=TRUE)),top)
      lasso <- pick(abs(co[co!=0]))
      available <- ids
      svmRank <- character()
      folds <- lapply(1:5,function(repeatIndex){
        fold <- integer(length(y))
        for(group in levels(y)){
          at <- which(y==group)
          fold[at] <- sample(rep(1:5,length.out=length(at)))
        }
        fold
      })
      while(length(available)>1L){
        imp <- setNames(numeric(length(available)),available)
        success <- 0L
        for(fold in folds)for(k in 1:5){
          tr <- fold!=k
          te <- !tr
          xv <- x[te,available,drop=FALSE]
          fit <- kernlab::ksvm(x[tr,available,drop=FALSE],y[tr],type="C-svc",kernel="rbfdot",
                               kpar=list(sigma=1/length(available)),C=1,scaled=FALSE)
          base <- mean(kernlab::predict(fit,xv)==y[te])
          for(feature in available){
            modified <- xv
            modified[,feature] <- sample(modified[,feature])
            imp[feature] <- imp[feature]+base-mean(kernlab::predict(fit,modified)==y[te])
          }
          success <- success+1L
        }
        stopifnot(success==25L)
        remove <- names(imp)[order(imp,names(imp))[1]]
        svmRank <- c(remove,svmRank)
        available <- setdiff(available,remove)
      }
      svmIds <- head(c(available,svmRank),top)
      rfPermutation <- function(x,y,...){
        m <- randomForest::randomForest(x=as.matrix(x),y=y,importance=TRUE,ntree=200,keep.forest=FALSE)
        unname(randomForest::importance(m,type=1,scale=TRUE)[,1])
      }
      bor <- Boruta::Boruta(as.data.frame(x),y,maxRuns=100,pValue=.01,doTrace=0,getImp=rfPermutation)
      borImp <- Boruta::attStats(bor)
      conf <- borImp[borImp$decision=="Confirmed",,drop=FALSE]
      borIds <- head(rownames(conf)[order(conf$medianImp,decreasing=TRUE)],top)
      forest <- randomForest::randomForest(x,y,ntree=100,importance=TRUE)
      trees <- which.min(forest$err.rate[,"OOB"])
      selectedForest <- randomForest::randomForest(x,y,ntree=trees,importance=TRUE)
      rf <- randomForest::importance(selectedForest,type=2)[,1]
      rfIds <- pick(rf[rf>0])
      xgb <- readLines("/tmp/five-xgb.tsv",warn=FALSE)
      xgb <- xgb[nzchar(xgb)]
      xgbIds <- head(ids[match(xgb,genes,nomatch=0L)],top)
      alg <- list(LASSO=lasso,SVM_RFE=svmIds,Boruta=borIds,RF=rfIds,XGBoost=xgbIds)
      labels <- setNames(genes,ids)
      votes <- data.frame(gene=genes,do.call(cbind,lapply(alg,function(v)match(ids,v))),check.names=FALSE)
      votes$consensus <- if(length(xgbIds)) rowSums(!is.na(votes[,-1,drop=FALSE]))==length(alg) else rep(NA,nrow(votes))
      common <- Reduce(intersect,alg)
      output <- data.frame(gene=character(),beta=numeric(),center=numeric(),scale=numeric())
      valid <- if(length(xgbIds)) "Strict intersection empty or too large for exploratory logistic fitting" else "XGBoost ranking required; four methods completed"
      if(length(common)&&length(common)<=min(20L,floor(min(table(y))/5))){
        z <- x[,common,drop=FALSE]
        fit <- stats::glm(y01~.,data=data.frame(z),family=stats::binomial())
        b <- stats::coef(fit)
        if(fit$converged&&all(is.finite(b))&&all(abs(b)<25)){
          names <- unname(labels[common])
          output <- data.frame(gene=c("Intercept",names),beta=unname(b),center=c(0,unname(centers[names])),scale=c(1,unname(scales[names])))
          valid <- "Fitted"
        }else valid <- "Logistic model did not converge or was separated"
      }
      utils::write.table(votes,"/tmp/five-ranks.tsv",sep="\t",quote=FALSE,row.names=FALSE,na="")
      utils::write.table(output,"/tmp/five-coefs.tsv",sep="\t",quote=FALSE,row.names=FALSE)
      writeLines(c(as.character(cv$lambda.min),as.character(trees),valid,as.character(top),as.character(length(xgbIds)>0)),"/tmp/five-meta.tsv")
    })`);
    return await Promise.all(paths.slice(1,4).map(async path=>new TextDecoder().decode(await r.FS.readFile('/tmp/'+path)).trim()));
  }finally{await r.evalRVoid(`unlink(file.path("/tmp", c(${paths.map(n=>JSON.stringify(n)).join(',')})))`);}
}

export async function planAnnotationTests(tsv){
  const r=await ready();
  await r.FS.writeFile('/tmp/plan-annotation-input.tsv',new TextEncoder().encode(tsv));
  try{
    await r.evalRVoid(`local({
      d <- utils::read.delim("/tmp/plan-annotation-input.tsv",check.names=FALSE)
      items <- unique(d$feature)
      out <- lapply(items,function(name){
        z <- d[d$feature==name,]
        a <- z$value[z$group==0]
        b <- z$value[z$group==1]
        test <- if(z$family[1]=="response")"Fisher exact" else "Wilcoxon rank sum"
        if(min(length(a),length(b))<3 || length(unique(z$value))<2)
          return(data.frame(feature=name,n_low=length(a),n_high=length(b),difference=NA_real_,p=NA_real_,test=test))
        p <- if(z$family[1]=="response")stats::fisher.test(table(factor(z$group,levels=0:1),factor(z$value,levels=0:1)))$p.value else
          suppressWarnings(stats::wilcox.test(a,b,exact=FALSE)$p.value)
        effect <- if(z$family[1]=="response")mean(b)-mean(a) else stats::median(b)-stats::median(a)
        data.frame(feature=name,n_low=length(a),n_high=length(b),difference=effect,p=p,test=test)
      })
      tab <- do.call(rbind,out)
      tab$padj <- p.adjust(tab$p,"BH")
      utils::write.table(tab,"/tmp/plan-annotation-out.tsv",sep="\t",quote=FALSE,row.names=FALSE)
    })`);
    return new TextDecoder().decode(await r.FS.readFile('/tmp/plan-annotation-out.tsv')).trim();
  }finally{await r.evalRVoid('unlink(c("/tmp/plan-annotation-input.tsv","/tmp/plan-annotation-out.tsv"))');}
}

// Uploaded identifiers never enter R code. All model inputs below are numeric matrices.
async function numericAnalysis(matrix,script) {
  const r=await ready();
  const width=matrix[0].length;
  const values=new Float64Array(matrix.length*width);
  matrix.forEach((row,i)=>{
    if(row.length!==width)throw Error('Inconsistent numeric matrix dimensions');
    values.set(row,i*width);
  });
  const file='/tmp/plan-numeric.bin';
  await r.FS.writeFile(file,new Uint8Array(values.buffer));
  try{
    await r.evalRVoid(`local({
      x <- matrix(readBin("/tmp/plan-numeric.bin",double(),n=${values.length},endian="little"),ncol=${width},byrow=TRUE)
      stopifnot(all(is.finite(x)))
      ${script}
      write.table(result,"/tmp/plan-estimates.tsv",quote=FALSE,sep="\t",row.names=FALSE,col.names=FALSE)
    })`);
    const data=await r.FS.readFile('/tmp/plan-estimates.tsv');
    return new TextDecoder().decode(data).trim().split('\n').map(line=>line.split('\t').map(Number));
  }finally{
    await r.evalRVoid('unlink(c("/tmp/plan-numeric.bin","/tmp/plan-estimates.tsv"))');
  }
}

export async function hubContrasts(scores,groups) {
  const r=await ready();
  await packageReady(r,'limma');
  const results=await numericAnalysis([...groups,...scores],`
    labels <- seq_len(${groups.length})
    a <- x[-labels,,drop=FALSE]
    result <- do.call(rbind,lapply(labels,function(i){
      g <- x[i,]
      fit <- limma::eBayes(limma::lmFit(a,model.matrix(~g)))
      p <- fit$p.value[,2]
      cbind(fit$coefficients[,2],p,p.adjust(p,"BH"))
    }))
  `);
  return {results,version:await r.evalRString('as.character(packageVersion("limma"))')};
}

export async function mrDiagnostics(estimates){
  if(!estimates.length)return [];
  const matrix=estimates.flatMap(({instruments},i)=>instruments.map(x=>[i,x.bx,x.by,x.sy]));
  return numericAnalysis(matrix,`
    result <- do.call(rbind,lapply(unique(x[,1]),function(i){
      a <- x[x[,1]==i,,drop=FALSE]
      n <- nrow(a)
      exposure <- abs(a[,2])
      outcome <- a[,3]*sign(a[,2])
      w <- a[,4]^-2
      slope <- sum(w*exposure*outcome)/sum(w*exposure^2)
      q <- sum(w*(outcome-slope*exposure)^2)
      intercept <- p <- NA_real_
      if(n>=3L && length(unique(exposure))>1L){
        model <- lm(outcome ~ exposure, weights=w)
        if(model$rank==2L){
          sm <- summary(model)
          intercept <- unname(coef(model)[1])
          se <- sqrt(sm$cov.unscaled[1,1])*max(1,sm$sigma)
          p <- 2*pt(-abs(intercept/se),df=n-2L)
        }
      }
      c(if(n>1L) pchisq(q,n-1L,lower.tail=FALSE) else NA_real_,intercept,p)
    }))
  `);
}

export async function partialP(rho,n,covariates=1){
  if(![0,1].includes(covariates)||!Number.isInteger(n)||n<4||!rho.every(Number.isFinite))throw Error('Invalid partial correlations.');
  const r=await ready();
  const result=await r.evalR('local({x<-c('+rho.join(',')+');d<-'+(n-2-covariates)+'; 2*pt(-abs(x)*sqrt(d/pmax(1-x^2,1e-14)),df=d)})');
  try{return await result.toArray();}
  finally{await r.destroy(result);}
}

// Evaluate the small two-sided tails directly, including fractional Satterthwaite df.
export async function contrastTails(pairs) {
  const valid=pairs.map(([t,df])=>Number.isFinite(t)&&Number.isFinite(df)&&df>0);
  const ts=pairs.map(([t],i)=>valid[i]?Math.abs(t):0);
  const dfs=pairs.map(([,df],i)=>valid[i]?df:1);
  const r=await ready();
  const result=await r.evalR('2 * stats::pt(-c('+ts.join(',')+'), df=c('+dfs.join(',')+'))');
  try{return await result.toArray();}
  finally{await r.destroy(result);}
}

export const differential = runR;
const scripts = new Map();
async function bulkProgram(name) {
  if (!scripts.has(name)) {
    const res = await fetch(name + new URL(import.meta.url).search);
    if (!res.ok) throw Error(name + ' HTTP ' + res.status);
    scripts.set(name, await res.text());
  }
  return scripts.get(name);
}

export async function fitRidge(train, labels, held) {
  const size = train.length;
  const k = train[0].length;
  const data = train.concat(held).map((row, i) => [labels[i] ?? 0, ...row]);
  const fit = await numericAnalysis(data, (await bulkProgram('workbench-models.R')) + `
    training <- seq_len(${size})
    result <- matrix(fit_ridge(x[training,-1,drop=FALSE],x[training,1],x[-training,-1,drop=FALSE]),1)`);
  const [values] = fit;
  return {mean:values.slice(0,k),sd:values.slice(k,2*k),w:values.slice(2*k,3*k),
    bias:values[3*k],probabilities:values.slice(3*k+1)};
}

export async function bootstrapEffects(expression, draws) {
  const n = expression.length;
  return numericAnalysis(expression.concat(draws), (await bulkProgram('workbench-models.R')) +
    `\nresult <- bootstrap_effects(x[seq_len(${n}),,drop=FALSE],x[-seq_len(${n}),,drop=FALSE])`);
}

export async function overlapTests(tests) {
  const values = await numericAnalysis(tests, (await bulkProgram('workbench-models.R')) +
    '\nresult <- matrix(overlap_tests(x),ncol=1)');
  return values.map(row => row[0]);
}

export async function fisherExact(table) {
  const [[p]] = await numericAnalysis(table, 'result <- matrix(stats::fisher.test(x, alternative="two.sided")$p.value,1)');
  return p;
}

export async function participantContrasts(scores, blocks) {
  const group = [], subject = [];
  blocks.forEach((arms, id) => arms.forEach((ids, arm) => ids.forEach(i => {
    group[i] = arm;
    subject[i] = id + 1;
  })));
  const values = await numericAnalysis([subject,group,...scores], (await bulkProgram('workbench-contrasts.R')) +
    '\nresult <- participant_contrasts(x[-(1:2),,drop=FALSE],t(x[1:2,,drop=FALSE]))');
  const fields = ['reference','comparison','delta','r','df','se','within','withinR','pairSE'];
  return values.map(row => Object.fromEntries(fields.map((key,i) => [key,row[i]])));
}

async function setAnalysis(matrix, sets, script, command) {
  const r = await ready();
  const inputs = '/tmp/analysis-values.bin', setsFile = '/tmp/analysis-sets.tsv';
  const columns = matrix[0].length;
  const bytes = new Float64Array(columns * matrix.length);
  matrix.forEach((row,i) => bytes.set(row,i*columns));
  try {
    await r.FS.writeFile(inputs, new Uint8Array(bytes.buffer));
    await r.FS.writeFile(setsFile, new TextEncoder().encode(sets.map(set => set.join('\t')).join('\n')+'\n'));
    const output = await r.evalR(`local({
      ${await bulkProgram(script)}
      values <- readBin("${inputs}",double(),n=${bytes.length},endian="little")
      sets <- lapply(strsplit(readLines("${setsFile}"),"\\t",fixed=TRUE),as.integer)
      as.numeric(t(${command}))
    })`);
    try {
      const values = await output.toArray();
      const width = values.length / sets.length;
      if (!Number.isInteger(width)) throw Error('Incorrect set analysis dimensions');
      return sets.map((_,i) => values.slice(i*width, (i+1)*width));
    } finally { await r.destroy(output); }
  } finally { await r.evalRVoid(`unlink(c("${inputs}","${setsFile}"))`); }
}

export function pathwayActivity(matrix, sets) {
  return setAnalysis(matrix,sets,'workbench-contrasts.R',
    `empirical_gsva(matrix(values,ncol=${matrix[0].length},byrow=TRUE),sets)`);
}

export function geneSetTest(weights, sets) {
  return setAnalysis([weights],sets,'workbench-gsea.R','run_gsea(values,sets)');
}

export async function rankHubs(edges, top, methodCount, maxVisits, cliqueRows) {
  const r = await ready();
  const path = '/tmp/wb-topology.tsv';
  const countPath = '/tmp/wb-cliques.tsv';
  if (![top,methodCount,maxVisits].every(Number.isInteger)) throw Error('Invalid network settings');
  try {
    const text = edges.map(([a,b]) => a+'\t'+b).join('\n')+'\n';
    await r.FS.writeFile(path, new TextEncoder().encode(text));
    if (cliqueRows) {
      const histogram = cliqueRows.map(row => row.join('\t')).join('\n')+'\n';
      await r.FS.writeFile(countPath, new TextEncoder().encode(histogram));
    }
    return await r.evalRString(`local({top <- ${top}; methodCount <- ${methodCount}; maxVisits <- ${maxVisits}
      countPath <- ${cliqueRows ? '"'+countPath+'"' : 'NULL'}
      ${await bulkProgram('workbench-topology.R')}
    })`);
  } finally { await r.evalRVoid(`unlink(c("${path}", "${countPath}"))`); }
}

export function signatureScores(matrix, sets, method) {
  if (!['signed','mean','ssgsea','raw'].includes(method)) throw Error('Invalid scoring method');
  return setAnalysis(matrix,sets,'workbench-contrasts.R',
    `signature_scores(matrix(values,ncol=${matrix[0].length},byrow=TRUE),sets,"${method}")`);
}

export function xcellAdjust(matrix, sets, calibration) {
  const values=calibration.flat();
  if (!values.every(Number.isFinite)||values.length!==sets.length*(sets.length+2)) throw Error('Invalid xCell calibration');
  return setAnalysis(matrix,sets,'workbench-contrasts.R',
    `xcell_adjust(matrix(values,ncol=${matrix[0].length},byrow=TRUE),sets,matrix(c(${values.join(',')}),nrow=length(sets),byrow=TRUE))`);
}

export async function permutationTest(scores, weights) {
  const n=scores.length;
  return numericAnalysis(scores.concat(weights),(await bulkProgram('workbench-models.R'))+
    '\nresult <- permutation_test(x[seq_len('+n+'),,drop=FALSE],x[-seq_len('+n+'),,drop=FALSE])');
}

export async function rankDiagnostics(matrix, mode) {
  if (!['spearman','partial','effects','panel'].includes(mode)) throw Error('Invalid association test');
  return numericAnalysis(matrix,(await bulkProgram('workbench-contrasts.R'))+
    '\nresult <- rank_diagnostics(x,"'+mode+'")');
}

export async function survivalSplit(data, grid, p, seed) {
  if (!Number.isSafeInteger(p)||p<1||!Number.isSafeInteger(seed)) throw Error('Invalid survival settings');
  const r=await ready();
  const writer=new TextEncoder();
  try {
    await r.FS.writeFile('/tmp/wb-surv-data.tsv', writer.encode(data+'\n'));
    await r.FS.writeFile('/tmp/wb-surv-grid.tsv', writer.encode(grid+'\n'));
    return await r.evalRString(`local({p <- ${p}; seed <- ${seed}
      ${await bulkProgram('workbench-survival-trees.R')}
      ${await bulkProgram('workbench-survival.R')}
    })`);
  } finally { await r.evalRVoid('unlink(c("/tmp/wb-surv-data.tsv","/tmp/wb-surv-grid.tsv"))'); }
}

export async function tideScores(matrix) {
  return numericAnalysis(matrix,(await bulkProgram('workbench-extra.R'))+'\nresult <- tide_scores(x)');
}

export async function cmapScores(matrix) {
  return numericAnalysis(matrix,(await bulkProgram('workbench-extra.R'))+'\nresult <- cmap_scores(x)');
}

export async function cvMetrics(prob, labels, decision=0.5) {
  if (!Number.isFinite(decision)) throw Error('Invalid threshold');
  return numericAnalysis([prob,labels],(await bulkProgram('workbench-contrasts.R'))+
    '\nresult <- cv_metrics(x[1,],x[2,],'+decision+')');
}

export async function survivalMetrics(mode, matrix, targets=[]) {
  if (!['screen','concordance','baseline','horizons','summary'].includes(mode) ||
      !targets.every(Number.isFinite)) throw Error('Invalid survival validation settings');
  const settings = 'validationMode <- "' + mode + '"\nvalidationTargets <- as.numeric(c(' + targets.join(',') + '))\n';
  return numericAnalysis(matrix, settings + await bulkProgram('workbench-survival.R'));
}
