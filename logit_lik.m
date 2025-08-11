function [ll,dll,H]=logit_lik(y,x,b)

%Logit score and hessian
%
%Input:
%
%y=dependent variable
%
%x=covariates (excluding time dummies)
%
%b=initial value of parameters
%
%Output:
%
%ll=estimated log-likelihood
%
%dll=score
%
%H=Hessian

[N,K]=size(x);
z=x*b;

ll=sum(y.*z-log(1+exp(z)));

dll=y'*x-(exp(z)./(1+exp(z)))'*x;
dll=dll';

H=zeros(K,K);
for i=1:1:N
    s=y(i)*x(i,:)-exp(z(i))/(1+exp(z(i)))*x(i,:);
    H=H+s'*s;
end