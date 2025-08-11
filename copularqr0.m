function [beta,theta,m_min]=copularqr0(y,x,prop,nq,family,gridtheta)

%Estimation of the structural quantile function for the control group with
%a parametric copula:
%
%Input:
%
%y=dependent variable
%
%x=regressors
%
%prop=propensity score
%
%nq=number of quantiles in grid
%
%family=copula family
%
%gridtheta=grid of values for copula parameter
%
%Output:
%
%beta=estimated slope parameters
%
%theta=estimated copula parameter
%
%m_min=value of objective function at the optimum

x=[x,ones(size(x,1),1)];
[N,K]=size(x);

gridq=linspace(1/(nq+1),nq/(nq+1),nq);

phi=prop;
m=zeros(length(gridtheta),1);
betas=zeros(K,nq,length(gridtheta));
for i1=1:1:length(gridtheta)
    theta=gridtheta(i1);
    C=reshape(copulacdf(family,[kron(ones(N,1),gridq'),kron(prop,ones(nq,1))],theta),nq,N)';
    G=(ones(N,1)*gridq-C)./((1-prop)*ones(1,nq));
    beta=zeros(K,nq);
    for i2=1:1:nq
        beta(:,i2)=rqr_fnm(x, y, G(:,i2));
    end
    betas(:,:,i1)=beta;
    m(i1)=abs(phi'*(mean(double(y*ones(1,nq)<=x*beta)-G,2)));
end

[m_min,argminf]=min(m);
theta=gridtheta(argminf);
beta=reshape(betas(:,:,argminf),K,nq);