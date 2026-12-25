# Check the two anchor constants directly by integer endpoint choices.
# This implementation does not use the prices in the Python computation.
x <- read.csv('inputs/itp.csv',stringsAsFactors=FALSE)
rates <- function(v) {
  a <- strsplit(as.character(v),'/',fixed=TRUE)
  vapply(a,function(b)if(length(b)==1)as.numeric(b)else as.numeric(b[1])/as.numeric(b[2]),numeric(1))
}
proof <- read.csv('results/chord.csv')
summary <- list()
for(site in unique(x$site)){
  cells <- list()
  ref=x[x$site==site & x$arm=='Control',]
  for(year in c(2005,2006,2009,2015)){
    X=x[x$site==site & x$arm!='Control' & x$year==year,]
    Y=ref[ref$year==year,]
    nx=nrow(X);ny=nrow(Y)
    mx=sum(1-X$event);my=sum(1-Y$event)
    control=ref[ref$year!=year,]
    mass=1/as.numeric(table(control$year)[as.character(control$year)])
    first=function(d){
      k=order(d)
      d[k[which(cumsum(mass[k])>=14.4-1e-10)[1]]]
    }
    low=first(control$days);high=first(ifelse(control$event==1,control$days,Inf))
    v=proof[proof$site==site & proof$year==year,]
    stopifnot(nrow(v)==2*(high-low)+1, min(v$cut)==low, max(v$cut)==high)
    v$code=2*v$cut-v$from_below
    vals=do.call(rbind,lapply(seq_len(nrow(v)),function(i){
      t=v$cut[i]
      mark=v$from_below[i]
      a=X$days[X$event==1]-t
      b=Y$days[Y$event==1]-t
      tax=sum((a-120)*(a>120 & a<=150))/nx+sum((b-120)*(b>120 & b<=150))/ny
      fixed=function(z)length(z)-findInterval(0:119,sort(z))
      ar=fixed(a);br=fixed(b);s=(sum(b> -mark)+my)/ny
      dd=(sum(ar)/nx)-(sum(br)+120*my)/ny
      best=Inf
      for(k in 0:mx){
        A=(ar+k)/nx
        p=(sum(a> -mark)+k)/nx
        # 2U-D is piecewise linear in the number of controls at the cap.
        # Evaluate all control endpoint counts, including endpoints of ties.
        base=br/ny
        shifts=sort(-(base+pmax(A-s,p-1)))
        sums=c(0,cumsum(shifts))
        y=(0:my)/ny
        cnt=findInterval(y,shifts)
        costs=2*(cnt*y-sums[cnt+1])-sum(A)-sum(base)-120*y
        best=min(best,costs)
      }
      need=14.4-sum(mass[control$days<=t-mark & control$event==1])
      before=14.4-sum(mass[control$days<t & control$event==1])+my/ny
      c(G=best-tax,D=dd-tax,A=need,B=before)
    }))
    stopifnot(all(vals[,'G']>=rates(v$lower_G_less_penalty)-1e-9))
    stopifnot(max(abs(vals[,'D']-rates(v$lower_D_less_penalty)))<1e-10)
    cells[[as.character(year)]]=cbind(vals,tick=v$code)
  }
  gs=sapply(cells,function(k)min(k[,'G']))
  if(site=='UT'){
    a=cells[['2005']];b=cells[['2009']]
    best=Inf
    for(i in seq_len(nrow(a)))for(j in seq_len(nrow(b))){
      g=a[i,'tick'];h=b[j,'tick']
      if(g<h && a[i,'A']>=b[j,'B']-1e-10)next
      if(h<g && b[j,'A']>=a[i,'B']-1e-10)next
      best=min(best,a[i,'G']+b[j,'G'])
    }
    gs['2005']=best;gs['2009']=0
  }
  summary[[site]]=c(G=sum(gs),D=sum(sapply(cells,function(k)min(k[,'D']))))
}
ans=colSums(do.call(rbind,summary))/12
print(summary)
print(ans,digits=13)
stopifnot(max(abs(ans-c(84691/1033344,49551389/3788928)))<1.e-9)
cat('PASS 776 marks and two adjusted bounds via a separate endpoint calculation\n')
