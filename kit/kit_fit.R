# 모형 하나를 적합한다. kit_drive.py만 부른다: Rscript --vanilla kit_fit.R <호 폴더> <모형 id> <실행 표>
#  종료 코드: 0 성공, 20 비교용 우도 실패(기록하고 계속), 92 그 밖의 모형 실패, 91 입력·행·해시·스레드·모드 기록 문제(비교용 우도도 멈춤)
#  계수·WAIC·적합값은 출력하지 않는다. 설정이나 근사를 바꿔 다시 적합하지 않는다. INLA safe=TRUE는 그대로 둔다.
suppressPackageStartupMessages({library(INLA);library(Matrix)})
a<-commandArgs(TRUE);stopifnot(length(a)==3L);ROOT<-a[1];id<-a[2];P<-function(...)file.path(ROOT,...)
KIT<-normalizePath(dirname(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
od<-P("결과",id);say<-function(...)cat(sprintf(...),"\n",sep="")
jw<-function(x,f){t<-paste0(f,".tmp");writeLines(jsonlite::toJSON(x,auto_unbox=TRUE,pretty=TRUE,digits=NA,null="null"),t);stopifnot(file.rename(t,f))}
hard<-function(why){if(dir.exists(od)&&!file.exists(file.path(od,"status.json")))jw(list(id=id,status="HARD_STOP",reason=why,time=format(Sys.time())),file.path(od,"status.json"));say("HARD %s: %s",id,why);quit(save="no",status=91L)}
CF<-jsonlite::fromJSON(P("config.json"),simplifyVector=TRUE);MOCK<-isTRUE(CF$mock)
tk<-list.files(P("기록"),pattern="^실행표$",recursive=TRUE,full.names=TRUE);if(!length(tk)||!any(vapply(tk,function(f)identical(readLines(f),a[3]),NA)))hard("실행기(kit_drive.py)를 거치지 않음")
rc<-function(f)read.csv(f,stringsAsFactors=FALSE,check.names=FALSE,fileEncoding="UTF-8",na.strings=character(0),colClasses="character")
MD<-rc(P("목록","고정_모형.csv"));SG<-rc(P("목록","고정_서명.csv"));m<-as.list(MD[MD$id==id,]);w<-SG[SG$id==id,];if(length(m$id)!=1L||nrow(w)!=1L)hard("목록에 없는 모형")
if(dir.exists(od))hard("이전 실행이 있음");LIK<-m$role=="비교용 우도";BIN<-m$family%in%c("binomial","betabinomial");vars<-strsplit(m$vars,";",fixed=TRUE)[[1]];n<-CF$n_area;Tn<-CF$n_time
## 입력: 패널을 그대로 쓴다. 채우거나 표준화하지 않는다
d<-read.csv(P(CF$panel),stringsAsFactors=FALSE,check.names=FALSE,fileEncoding="UTF-8-BOM");d<-d[d[[m$rows]]==1,];d<-d[order(d$year,d$area),];rownames(d)<-NULL
d$time<-d$year-CF$year_start+1L;d$yiid<-d$time;d$id<-seq_len(nrow(d));d$st<-(d$time-1L)*n+d$area;if(BIN)d$NTR<-d[[m$ntcol]] else d$EOFF<-d[[m$ecol]]
.md5<-function(x)digest::digest(paste(x,collapse="\n"),algo="md5",serialize=FALSE)
sig_make<-function(d,E,Nt){o<-order(d$year,d$area);d<-d[o,,drop=FALSE];k<-sprintf("%d,%d",as.integer(d$year),as.integer(d$area));y<-d[[m$y]]
  if(BIN){if(!is.null(E)||length(Nt)!=nrow(d))return("Ntrials가 다름");t<-sprintf("NA,%.0f,%.9e",Nt[o],d[[m$offcol]])}else{if(!is.null(Nt)||length(E)!=nrow(d))return("E가 다름");t<-sprintf("%.9e,NA,NA",E[o])}
  if(any(y!=round(y)))return("결과가 정수가 아님");x<-c(paste(vars,collapse=","),do.call(paste,c(lapply(vars,function(v)sprintf("%.8f",d[[v]])),sep=",")));if(m$struct=="sidoyear")x<-c(x,sprintf("%d",as.integer(d$sido_year)))
  g<-c(n_rows=as.character(nrow(d)),rows_md5=.md5(k),y_md5=.md5(sprintf("%s,%.0f,%s",k,y,t)),x_md5=.md5(x));b<-names(g)[g!=unlist(w[1,names(g)])];if(length(b))return(paste(b,collapse=","))
  if(!all(d$time==d$year-CF$year_start+1L)||!all(d$yiid==d$time)||!all(d$time%in%seq_len(Tn))||!all(d$area%in%seq_len(n))||!all(d$st==(d$time-1L)*n+d$area)||!identical(as.integer(d$id)[order(o)],seq_along(o)))return("연도·지역·행 번호가 다름")
  ""}
.norm<-function(f)gsub("[[:space:]`]","",gsub("\"","'",paste(deparse(f,width.cutoff=500L),collapse="")))
g<-INLA::inla.read.graph(P(CF$graphs[[m$graph]]));if(g$n!=n)hard("그래프 지역 수가 다름")
pcU<-function(u=0.5,al=0.01,pu=0.5,pa=2/3)list(prec=list(prior="pc.prec",param=c(u,al)),phi=list(prior="pc",param=c(pu,pa)))
pc<-pcU();pcp<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)));pcA<-pcU(1,0.01,0.5,0.5);pcB<-pcU(2,0.05,0.5,0.5);pcC<-pcU(0.5,0.01,0.5,0.5)
if(startsWith(m$struct,"KH")){source(file.path(KIT,"kit_kh.R"));z<-kh_matrices(c(KH2="II",KH3="III",KH4="IV")[[m$struct]],g,as.integer(Tn));if(!grepl(sprintf("rankdef=%d,",as.integer(z$rankdef)),m$formula,fixed=TRUE))hard("KH rankdef가 다름");KHQ<-INLA::inla.as.sparse(z$Q);KHC<-list(A=z$A,e=rep(0,z$rankdef))}
form<-as.formula(m$formula,env=.GlobalEnv);tl<-attr(terms(form),"term.labels");want<-c("(Intercept)",tl[!grepl("^f\\(",tl)]);if(!setequal(want,c("(Intercept)",vars)))hard("식의 변수가 목록과 다름")
FX<-list(mean=0,prec=4,mean.intercept=0,prec.intercept=0.001);CI<-list(control.vb=list(emergency=50));CC<-list(dic=TRUE,waic=TRUE,cpo=m$cpo=="1",config=FALSE);CP<-list(compute=TRUE,link=1)
inla.setOption(num.threads="1:1");inla.setOption(inla.timeout=as.numeric(m$timeout))
if(MOCK){if(!grepl("/kit_mock_",normalizePath(ROOT),fixed=TRUE))hard("가짜 엔진은 kit_mock_ 폴더에서만");source(file.path(KIT,"시험","mock_engine.R"));d<-mock_tamper(d,id)}
dir.create(od,recursive=TRUE)
r<-tryCatch(sig_make(d,if(BIN)NULL else d$EOFF,if(BIN)d$NTR else NULL),error=function(e)conditionMessage(e));if(!identical(r,""))hard(paste("적합 직전 입력이 고정값과 다름:",r))
th<-inla.getOption("num.threads");sf<-inla.getOption("safe");if(!identical(th,"1:1"))hard("스레드가 1:1이 아님");if(!isTRUE(sf))hard("safe가 꺼짐")
jw(list(id=id,threads=th,safe=sf,timeout=as.numeric(m$timeout),time=format(Sys.time())),file.path(od,"시작.json"))
cl<-if(BIN)quote(ENG(form,family=m$family,data=d,Ntrials=NTR,control.fixed=FX,control.compute=CC,control.predictor=CP,control.inla=CI,verbose=FALSE)) else quote(ENG(form,family=m$family,data=d,E=EOFF,control.fixed=FX,control.compute=CC,control.predictor=CP,control.inla=CI,verbose=FALSE))
cl[[1]]<-if(MOCK)quote(mock_inla) else quote(INLA::inla)
wn<-character(0);t0<-Sys.time();so<-file.path(od,"inla_stdout.txt");sink(so)
f<-tryCatch(withCallingHandlers(eval(cl),warning=function(e){wn<<-c(wn,conditionMessage(e));invokeRestart("muffleWarning")}),error=function(e)e)
sink();mins<-as.numeric(difftime(Sys.time(),t0,units="mins"));writeLines(wn,file.path(od,"warnings.txt"))
st<-list(id=id,role=m$role,family=m$family,formula=m$formula,sig=as.list(w[1,-1]),engine=if(MOCK)"MOCK" else "INLA",threads=th,safe_option=sf,safe_lines=sum(grepl("inla.core.safe",readLines(so,warn=FALSE),fixed=TRUE)),n_warnings=length(wn),minutes=mins)
H<-function(x)if(file.exists(file.path(od,x)))digest::digest(file=file.path(od,x),algo="sha256") else NULL
done<-function(status,why,code,out){st$status<-status;st$reason<-why;st$outputs<-stats::setNames(lapply(out,H),out);st$time<-format(Sys.time());jw(st,file.path(od,"status.json"));say("%s %s%s",status,id,if(nzchar(why))paste0(": ",why) else "");quit(save="no",status=code)}
soft<-function(why)done(if(LIK)"FAILED_ALLOWED" else "FAILED",why,if(LIK)20L else 92L,c("시작.json","inla_stdout.txt","warnings.txt"))
if(inherits(f,"error")||inherits(f,"try-error")){x<-if(inherits(f,"error"))conditionMessage(f) else as.character(f);st$mode_status<-"객체 없음";soft(if(grepl("timeout|time limit|elapsed",x,ignore.case=TRUE))"시간초과" else paste("INLA 오류:",substr(gsub("[\r\n]+"," ",x),1,200)))}
if(!inherits(f,"inla")){st$mode_status<-"객체 없음";soft("inla 객체가 아님")}
A<-f$.args;if(!identical(as.character(A$num.threads),"1:1"))hard("INLA가 쓴 스레드 기록이 없거나 다름")
ms<-f$mode$mode.status;if(length(ms)!=1L||is.na(ms))hard("모드 상태 기록이 없음");st$mode_status<-as.character(ms);st$ok<-isTRUE(f$ok)
r<-tryCatch({x<-sig_make(as.data.frame(A$data),if(BIN)NULL else A$E,if(BIN)A$Ntrials else NULL);if(nzchar(x))x else if(!identical(A$family,m$family))"우도" else if(!identical(.norm(A$formula),.norm(form)))"식" else ""},error=function(e)conditionMessage(e));if(!identical(r,""))hard(paste("INLA가 받은 입력이 다름:",r));st$received<-"일치"
if(!isTRUE(f$ok))soft("ok가 TRUE가 아님");if(ms!=0)soft(paste("모드 상태",ms))
s<-f$summary.fixed;gn<-gsub("`","",rownames(s));if(is.null(s)||!setequal(gn,want)||anyDuplicated(gn))soft("고정효과가 빠지거나 더 있음")
q<-c("mean","sd","0.025quant","0.975quant");if(any(!is.finite(as.matrix(s[,q]))))soft("고정효과가 유한하지 않음")
fv<-f$summary.fitted.values;if(is.null(fv)||nrow(fv)!=nrow(d))hard("적합값 행 수가 다름");if(any(!is.finite(fv$mean)))soft("적합값이 유한하지 않음")
wa<-f$waic$waic;wok<-length(wa)==1L&&is.finite(wa);if(m$need_waic=="1"&&!wok)soft("WAIC가 없거나 유한하지 않음")
if(m$cpo=="1"&&(length(f$cpo$pit)!=nrow(d)||length(f$cpo$cpo)!=nrow(d)))soft("CPO·PIT 행 수가 다름")
## 저장: 반올림하지 않는다(%.17g)
G<-function(x)sprintf("%.17g",x);cw<-function(x,nm)write.csv(x,file.path(od,nm),row.names=FALSE,quote=FALSE,fileEncoding="UTF-8")
cw(data.frame(variable=gn,mean=G(s$mean),sd=G(s$sd),lo=G(s[["0.025quant"]]),hi=G(s[["0.975quant"]])),"fixed.csv")
cw(data.frame(waic=if(wok)G(wa) else "NA",p_eff=if(wok&&length(f$waic$p.eff)==1L)G(f$waic$p.eff) else "NA"),"fit.csv")
out<-c("시작.json","inla_stdout.txt","warnings.txt","model.rds","fixed.csv","fit.csv","shape.json")
if(m$cpo=="1"){cw(data.frame(year=d$year,area=d$area,cpo=G(f$cpo$cpo),pit=G(f$cpo$pit),failure=if(length(f$cpo$failure)==nrow(d))G(f$cpo$failure) else "NA"),"cpo.csv");out<-c(out,"cpo.csv")}
jw(list(n_fitted=nrow(fv),n_fixed=nrow(s),hyper=I(as.character(rownames(f$summary.hyperpar))),n_hyper=if(is.null(f$summary.hyperpar))0L else nrow(f$summary.hyperpar),random=lapply(f$summary.random,nrow)),file.path(od,"shape.json"))
f<-f[intersect(names(f),c("summary.fixed","marginals.fixed","summary.random","summary.hyperpar","marginals.hyperpar","summary.fitted.values","waic","dic","cpo","mode","ok","cpu.used"))];saveRDS(f,file.path(od,"model.rds"))
done("OK","",0L,out)
