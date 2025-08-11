clear
clc

%Parameters to simulate data
gamma1=2;
gamma2=.4;
gamma3=-2;
gamma=[gamma1;gamma2;gamma3];
beta11=4;
beta12=1;
beta21=1;
beta22=2;
beta31=-2;
beta32=1;
beta41=1;
beta42=2;
lx=1;
ux=2;
theta13=.5;
theta23=.25;
theta12=0;
theta=[1,theta12,theta13;
    theta12,1,theta23;
    theta13,theta23,1];
order1=2;
order2=3;
family='Gaussian';
N=2000;%Sample size
K=2;%Number of covariates (including constant)

%Grids
nq=99;
gridq=linspace(1/(nq+1),nq/(nq+1),nq);%Grid of evenly spaced quantiles to be used in the estimation
for i1=1:1:nq
    gridq(1,i1)=round((nq+1)*gridq(1,i1))/(nq+1);%This is to avoid some numerical issues (quantiles using linspace are not exact)
end
qind=linspace(1,2*nq-1,nq);

betagrid=[beta21+beta22*gridq+beta41+exp(beta42*gridq)./(1+gridq);
    beta11+tan((gridq-.5)*beta12)+beta31+beta32*norminv(gridq);
    beta41+exp(beta42*gridq)./(1+gridq);
    beta31+beta32*norminv(gridq)];

mintheta=-.1;
maxtheta=.9;
stepstheta=21;
gridtheta=linspace(mintheta,maxtheta,stepstheta);

%Estimation parameters
gamma0=zeros(3,1);
maxit=20;
maxit1=20;
maxit2=20;
tol=10^-2;

%Generate sample
z1=rand(N,1);%Instrument
x=rand(N,1)*(ux-lx)+lx*ones(N,1);%Exogenous variable
z=[z1,x,ones(N,1)];
%Draw (U,V) from the copula distribution
copu=copularnd(family,theta,N);
V=copu(:,3);
U0=copu(:,2);
U1=copu(:,1);
clear copu
%Compute the endogenous variable X1 and the outcome Y
prop0=exp(z*gamma)./(1+exp(z*gamma));
d=double(V<=prop0);
y=((beta41+exp(beta42*U1)./(1+U1)+beta21+beta22*U1).*x+beta31+beta32*norminv(U1)+beta11+tan((U1-.5)*beta12)).*d+...
    ((beta41+exp(beta42*U0)./(1+U0)).*x+beta31+beta32*norminv(U0)).*(1-d);

%Estimate gamma and calculate the propensity score for each individual
[gammahat(:,i1),Hgamma]=logit(d,z,gamma0,maxit,tol);
prop=exp(z*gammahat(:,i1))./(1+exp(z*gammahat(:,i1)));
    
%Joint estimation of beta(tau) and theta: Gaussian, and Bernstein copulas
[betahat1_1,thetahat1_1,m1_1]=copularqr1(y(d==1),x(d==1),prop(d==1),nq,family,gridtheta);
[betahat0_1,thetahat0_1,m0_1]=copularqr0(y(d==0),x(d==0),prop(d==0),nq,family,gridtheta);
    
[betahat1_2,A1,m1_2]=berncop_rqr1(y(d==1),x(d==1),prop(d==1),nq,order1,maxit1,maxit2,tol,[]);
[betahat0_2,A0,m0_2]=berncop_rqr0(y(d==0),x(d==0),prop(d==0),nq,order1,maxit1,maxit2,tol,[]);
thetahat1_2=reshape(A1,(order1+1)^2,1);
thetahat0_2=reshape(A0,(order1+1)^2,1);

A1=berncoporder(A1,order2);
A0=berncoporder(A0,order2);
[betahat1_3,A1,m1_3]=berncop_rqr1(y(d==1),x(d==1),prop(d==1),nq,order2,maxit1,maxit2,tol,A1);
[betahat0_3,A0,m0_3]=berncop_rqr0(y(d==0),x(d==0),prop(d==0),nq,order2,maxit1,maxit2,tol,A0);
thetahat1_3=reshape(A1,(order2+1)^2,1);
thetahat0_3=reshape(A0,(order2+1)^2,1);
