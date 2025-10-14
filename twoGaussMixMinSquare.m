function x=twoGaussMixMinSquare(BinHeight,BinCenter, lb, ub)
    
% y=BinHeight;
% xt=BinCenter;
fun=@(x) twoGaussMix(x, BinHeight, BinCenter);
A = [];
b = [];                                 
Aeq = [0,0,0,0,1,1];
beq = [1];  %A+B=1
%%

% * * * * * * * * *%change here* * * * * * * * *
% lb=[0,0]
% ub=[Inf,Inf]
ni=5;
nj=5;
x0=zeros(6,1);
feval=zeros(nj*ni,1);
xeval=zeros(nj*ni,6);
p=0;
for i=1:ni                              %specify # of trial
    for j=1:nj
        p=p+1;
        x0(1)=rand*100;       %initial guess
        x0(2)=rand*10;
        x0(3)=rand*100;
        x0(4)=rand*10;
        x0(5)=rand;
        x0(6)=rand;
     

        options = optimoptions('fmincon','Display','off');
        [x,f] = fmincon(fun,x0,A,b,Aeq,beq,lb,ub,[],options);
        feval(p)=f;
        xeval(p,:)=x;
    end
end
 [minf,idx]=min(feval);
 x=xeval(idx(1),:);
end

