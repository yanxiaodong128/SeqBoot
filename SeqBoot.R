 library(nleqslv)  
 FindRoot = function(x,gamma1,gamma2,alpha) {
  return(pnorm(x-gamma2)-exp(2*gamma2*x)*pnorm(-x-gamma2)-1+alpha)
}

pvalue<-function(alpha,c,cv){
a<-integrate(function(y){exp(-(y^2-2*alpha*(abs(y-c)-abs(c))+alpha^2)/2)/sqrt(2*pi)-
alpha*exp(2*alpha*abs(y-c))*(1-pnorm(abs(c)+abs(y-c)+alpha,0,1))},lower = c, upper = cv)$value
res<-1-2*abs(a)
return(res)
}   




 MAX<-4000
 max<-400
 Qn1<-rep(0,max)
 Qn2<-rep(0,max) 
 Times1<-rep(0,max)
 Times2<-rep(0,max)
 n1<-20
  n2<-20
 mu1<-1
 mu2<--1
 D0<-seq(2,2.5,by=0.01)
 res<-array(0,dim=c(length(D0),2))
 for(l in 1:length(D0)){
 d0<-D0[l]
 mu12<-mu1-mu2
 Z_alpha<-nleqslv(1, FindRoot, control=list(btol=.000001),jacobian=TRUE,method="Newton",gamma1=gamma1,gamma2=-d0,alpha= 0.05)$x
 sigma1<-1
  sigma2<-1


 for(k in 1:max){
          x<-rnorm(n1,mu1,sigma1)
     
     y<-rnorm(n2,mu2,sigma2)
    xy<-c(x,y)
     mx<-mean(x)
     my<-mean(y)
     mxy<-mx-my
     sigmahat1<-sqrt((sum((x-mx)^2)/(n1-1)))
     sigmahat2<-sqrt((sum((y-my)^2)/(n2-1)))
     Tn1<-rep(0,MAX)
     Tn2<-rep(0,MAX)
    Tn3<-rep(0,MAX)
     Tn4<-rep(0,MAX)
     for(j in 1:MAX){
         if(((sum(Tn2[1:j]+Tn4[1:j]))/((MAX))+sum(Tn1[1:j]+Tn3[1:j])/(sqrt(MAX)*(sqrt(sigmahat1^2/n1+sigmahat2^2/n2))))<=0){
             xx<-sample(x,n1,replace=TRUE)
             yy<-sample(y,n2,replace=TRUE)
             Tn1[j]<-(mean(xx)-mean(yy)-mxy)
             Tn2[j]<-mean(x)-mean(y)}else{
                 xx<-sample(x,n1,replace=TRUE)
                 yy<-sample(y,n2,replace=TRUE)
                Tn3[j]<-(mean(yy)-mean(xx)+mxy)
                 Tn4[j]<-mean(y)-mean(x)}
        
     }
     Qn2[k]<-sum(Tn2+Tn4)/((MAX))+sum(Tn1+Tn3)/(sqrt(MAX)*(sqrt(sigmahat1^2/n1+sigmahat2^2/n2)))
     Qn1[k]<-(mx-my-d0)/(sqrt(sigmahat1^2/n1+sigmahat2^2/n2))
     Times1[k]<-(abs(Qn2[k])>Z_alpha)+0
     Times2[k]<-(Qn1[k]<(qnorm(0.05)))+0   
 }
  res[l,1]<-mean(Times1)
  res[l,2]<-mean(Times2)
  print(l)
    print(res[l,])
 }




