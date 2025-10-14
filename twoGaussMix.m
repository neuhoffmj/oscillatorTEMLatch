function f=twoGaussMix(x, BinHeight, BinCenter)
% Evaluate the square of residuals for a two Gaussian mixture model and some given data
% 
% BinHeight=evalin('base','BinHeight');
%   BinCenter=evalin('base','BinCenter');
y=BinHeight;
xt=BinCenter;
yt=zeros(1,length(xt));
for i=1:length(xt)
    yt(i)=x(5)/sqrt(2*pi*x(2)^2)*exp(-(xt(i)-x(1))^2/(2*x(2)^2))...
    +x(6)/sqrt(2*pi*x(4)^2)*exp(-(xt(i)-x(3))^2/(2*x(4)^2));
end
f=0;
for i=1:length(xt)
    f=f+((yt(i)-y(i)))^2;
end    
end
