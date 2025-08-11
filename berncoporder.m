function A2=berncoporder(A1,order)

%Function to express a Bernstein copula as another of higher order
%
%Input:
%
%A1=matrix with Bernstein copula parameters (square M+1 matrix, where M is
%the order)
%
%order=order of new Bernstein copula
%
%Output:
%
%A2=matrix with Bernstein copula parameters of higher order

orderold=length(A1)-1;
binoms=zeros(1,orderold+1);
for i=0:1:orderold
    binoms(i+1)=nchoosek(orderold,i);
end
polord=0:1:orderold;
grid=linspace(0,1,order+1);
P=(ones(order+1,1)*binoms).*(grid'.^(polord)).*(1-grid').^(orderold-polord);
C=P*A1*P';

binoms=zeros(1,order+1);
for i2=0:1:order
    binoms(i2+1)=nchoosek(order,i2);
end
polord=0:1:order;
P=(ones(order+1,1)*binoms).*(grid'.^(polord)).*(1-grid').^(order-polord);
A2=P\C/(P');