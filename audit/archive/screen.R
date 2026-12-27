library(survival)
check=function(d,u=1) {
 d$t=ceiling(d$t/u)
 a=aggregate(list(w=rep(1,nrow(d))),d,sum)
 f1=coxph(Surv(t,s)~x,d,ties="breslow")
 f2=coxph(Surv(t,s)~x,a,weights=w,ties="breslow")
 print(round(c(nrow(d),nrow(a),u,coef(f1),coef(f2),cox.zph(f1)$table[1,3],cox.zph(f2)$table[1,3]),6))
}
for(u in c(1,7,30,90)){
check(with(lung,data.frame(t=time,s=status==2,x=sex)),u)
check(with(veteran,data.frame(t=time,s=status,x=trt)),u)
check(with(subset(colon,etype==2),data.frame(t=time,s=status,x=rx)),u)
check(with(rotterdam,data.frame(t=dtime,s=death,x=meno)),u)
check(with(rotterdam,data.frame(t=rtime,s=recur,x=meno)),u)
}
