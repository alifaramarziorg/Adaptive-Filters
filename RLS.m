function [W,Epr,Epo] = RLS(x,d,lambda,nord,A_in)


P =10^6*eye(nord);%initialization
W = A_in;
Epr = [];
Epo = [];
for i=1 : length(x)-nord
    
    u = x(i:i+nord-1);
    u = flip(u);
    y = W'*u;
    Kn = (lambda^(-1)*P*u)/(1 + lambda^(-1)*u'*P*u);
    Eprs = d(i+nord-1)- y ;
    Epr=[Epr,Eprs];
    
    W = W + Kn*Eprs;
    Epos = d(i+nord-1) - W'*u;
    Epo = [Epo,Epos];
    P = lambda^(-1)*P - lambda^(-1)*Kn*u'*P;
   end


end