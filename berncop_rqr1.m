function [beta,A,m]=berncop_rqr1(y,x,prop,nq,M,maxit1,maxit2,tol,A)

%Estimation of the structural quantile function for the treatment group 
%with a Bernstein copula:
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
%M=order of Bernstein copula
%
%maxit1=maximum number of iterations finding a parameter value that reduces
%the objective function
%
%maxit2=maximum number of iterations without finding a parameter value that
%reduces the objective function
%
%tol=tolerance
%
%A=initial values for matrix with Bernstein copula parameters (may be
%empty)
%
%Output:
%
%beta=estimated slope parameters
%
%A=estimated matrix with Bernstein copula parameters
%
%m=value of objective function at the optimum

%Estimation of the structural quantile function for the treatment group 
%with a Bernstein copula:
%
%Input:
%y=dependent variable
%x=regressors
%prop=propensity score
%nq=number of quantiles in grid
%family=copula family
%gridtheta=grid of values for copula parameter
%
%Output:
%beta=estimated slope parameters
%theta=estimated copula parameter
%m_min=value of objective function at the optimum

x=[x,ones(size(y,1),1)];
[N,K]=size(x);

gridq=linspace(1/(nq+1),nq/(nq+1),nq);

%Instrument
phi=prop;

%Beta function
binoms=zeros(1,M+1);
for i1=0:1:M
    binoms(i1+1)=nchoosek(M,i1);
end

%P functions
polord=0:1:M;
P=(ones(nq,1)*binoms).*(gridq'.^(polord)).*(1-gridq').^(M-polord);
PP=zeros(N,M+1);
for i1=0:1:M
    PP(:,i1+1)=(prop.^(i1).*(1-prop).^(M-i1))*binoms(i1+1);
end

%A matrix
if isempty(A)==1
    grid=linspace(0,1,M+1);
    Amin=max(0,grid'+grid-1);
    Amax=min(grid,grid');
    repsinit=10;
    minit=zeros(repsinit+1,1);
    b=zeros(K,nq,repsinit+1);
    for i1=0:1:repsinit
        A=(Amin*(repsinit-i1)+Amax*i1)/repsinit;
        H=PP*A*P'./(prop*ones(1,nq));
        for i2=1:1:nq
            b(:,i2,i1+1)=rqr_fnm(x, y, H(:,i2));
        end
        minit(i1+1)=abs(phi'*(mean(double(y*ones(1,nq)<=x*b(:,:,i1+1))-H,2)));
    end
    [m,argminf]=min(minit);
    A=(Amin*(repsinit-argminf+1)+Amax*(argminf-1))/repsinit;
    beta=b(:,:,argminf);
    m_new=0;
else
    %H matrix
    H=PP*A*P'./(prop*ones(1,nq));

    %Initial beta estimates
    beta=zeros(K,nq);
    for i1=1:1:nq
        beta(:,i1)=rqr_fnm(x, y, H(:,i1));
    end
    %Initial objective function for the copula
    m=abs(phi'*(mean(double(y*ones(1,nq)<=x*beta)-H,2)));
    m_new=0;
end

i1=1;
i2=1;
% disp(['iteration: ' num2str(i1)]);
% disp(['objective function: ' num2str(m)]);
while (i1<maxit1) && (i2<maxit2) && (m_new-m<tol)
    B=(A(2:end,2:end)+A(1:end-1,1:end-1)-A(2:end,1:end-1)-A(1:end-1,2:end));
    rows=sort(datasample(1:M,2,'Replace',false));
    cols=sort(datasample(1:M,2,'Replace',false));
    eps=2*min(min(B(rows,cols)))*(rand(1,1)-.5);
    Bnew=B;
    Bnew(rows,cols)=B(rows,cols)+eps*(2*eye(2)-ones(2));
    Anew=A;
    for j1=2:1:M+1
        for j2=2:1:M+1
            Anew(j1,j2)=sum(sum(Bnew(1:j1-1,1:j2-1)));
        end
    end
    H=PP*Anew*P'./(prop*ones(1,nq));
    beta_new=zeros(K,nq);
    for i3=1:1:nq
        beta_new(:,i3)=rqr_fnm(x, y, H(:,i3));
    end
    m_new=abs(phi'*(mean(double(y*ones(1,nq)<=x*beta_new)-H,2)));
    if m_new<m
        i1=i1+1;
        i2=1;
        A=Anew;
        m=m_new;
        beta=beta_new;
%         disp(['iteration: ' num2str(i1)]);
%         disp(['objective function: ' num2str(m)]);
    else
        m_new=0;
        i2=i2+1;
    end
end