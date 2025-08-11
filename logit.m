function [b,H]=logit(y,x,beta0,maxit,tol)

%Logit estimator
%
%Input:
%
%y=dependent variable
%
%x=covariates
%
%beta0=initial value of parameters
%
%maxit=maximum number of iterations for convergence
%
%tol=maximum tolerance for convergence
%
%Output:
%
%b=estimated parameters
%
%H=estimated Hessian

[~,K]=size(x);

i1=0;
b=beta0;
H=eye(K);
dll=ones(K,1);
llold=-10^10;
ll=.5*llold;
while (max(abs(H\dll))>tol) && (i1<maxit) && (ll-llold>0)
    i1=i1+1;
    bold=b;
    llold=ll;
    [ll,dll,H]=logit_lik(y,x,bold);
    if ll-llold>0
        b=bold+H\dll;
        disp(['iteration: ' num2str(i1)]);
        disp(['log-likelihood: ' num2str(ll)]);
    else
        break;
    end
end