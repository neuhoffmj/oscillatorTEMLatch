clear

for bp = ["000600_000000", "000700_000000", "000800_000000", "000000_000600","000000_000700", "001500_000000", "000000_001500"]
% for bp = ["000000_000000"]
% clc
% close all    
inputSpreadsheet000000_000000MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/Angle Analysis/Publishable Neu Osc Diff/000000_000000/Corrected_ML/angles.csv";
inputSpreadsheet000000_001500MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/24-10-7 Oscillator Controls and sm samples/000_0150 crops/Cropped_Images/NN/angles.csv";
inputSpreadsheet001500_000000MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/24-10-7 Oscillator Controls and sm samples/0150_000 crops/Cropped_Images/NN/angles.csv";
% inputSpreadsheet000700_000600MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/24-10-7 Oscillator Controls and sm samples/070_060 crops/Cropped_Images/NN/angles.csv";
% inputSpreadsheet000600_000700MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/24-10-29 Osc Single Molecule/6_7/56kx crops/Cropped_Images/NN/angles.csv";
inputSpreadsheet000600_000000MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/From Nils/2025-08-28 Oscillator/L6 (fine)/50kx crops/Cropped_Images/NN/angles.csv";
inputSpreadsheet000700_000000MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/From Nils/2025-09-23 Oscillator/L7 (fine)/50kx crops/Cropped_Images/NN/angles.csv";
inputSpreadsheet000800_000000MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/From Nils/2025-09-23 Oscillator/L8 (fine)/50kx crops/Cropped_Images/NN/angles.csv";

inputSpreadsheet000000_000600MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/From Nils/2025-08-27 Oscillator/R6 (fine)/50kx/Cropped_Images/NN/angles.csv";
inputSpreadsheet000000_000700MLCorrected = "C:/Users/viper/Documents/Research/Data/TEM/From Nils/2025-08-27 Oscillator/R7 (fine)/50kx crops/Cropped_Images/NN/angles.csv";

% bp = ['000600_000000'];
% inputSpreadsheet = inputSpreadsheet000600_000000MLCorrected;

startingDir = "C:/Users/viper/Documents/Research/Data/TEM/Angle Analysis/Publishable Neu Osc Diff";
ML = true;
corrected = true;
saveClosedFrac = false;

plotRejects = 0;
plotCorrection = 0;
plotMeansUnconstrained = 0;
plotSide = 'left';
latches = 1;


eval(strcat('inputSpreadsheet = inputSpreadsheet',num2str(bp),'MLCorrected;'));

saveDir = strcat(startingDir,"/", bp);
if (ML && ~corrected)
    specificDir = strcat(saveDir, '/ML/' )
    opts = detectImportOptions(inputSpreadsheet);
    opts.VariableNamesLine = 3;
    inputTable = readtable(inputSpreadsheet ,opts);
    
    P0 = [inputTable.x inputTable.y];
    P1 = [inputTable.x_1 inputTable.y_1];
    P2 = [inputTable.x_2 inputTable.y_2];
    
    P3 = [inputTable.x_3 inputTable.y_3];
    P4 = [inputTable.x_4 inputTable.y_4];
    P5 = [inputTable.x_5 inputTable.y_5];
    
    P6 = [inputTable.x_6 inputTable.y_6];
    P7 = [inputTable.x_7 inputTable.y_7];
    P8 = [inputTable.x_8 inputTable.y_8];
    
    a0 = P2 - P1;
    a0 = vecnorm(a0, 2, 2);
    b0 = P1 - P0;
    b0 = vecnorm(b0, 2, 2);
    c0 = P2 - P0;
    c0 = vecnorm(c0, 2, 2);
    
    leftAngle = acosd((a0.^2 + b0.^2 - c0.^2)./(2.*a0.*b0));
    
    a1 = P5 - P4;
    a1 = vecnorm(a1, 2, 2);
    b1 = P4 - P3;
    b1 = vecnorm(b1, 2, 2);
    c1 = P5 - P3;
    c1 = vecnorm(c1, 2, 2);
    
    centerAngle = acosd((a1.^2 + b1.^2 - c1.^2)./(2.*a1.*b1));
    
    a2 = P8 - P7;
    a2 = vecnorm(a2, 2, 2);
    b2 = P7 - P6;
    b2 = vecnorm(b2, 2, 2);
    c2 = P8 - P6;
    c2 = vecnorm(c2, 2, 2);
    
    rightAngle = acosd((a2.^2 + b2.^2 - c2.^2)./(2.*a2.*b2));
    
    numAngles = size(leftAngle,1);
elseif (ML && corrected)
    specificDir = strcat(saveDir, '/Corrected_ML/' );
    AngleData = readtable(inputSpreadsheet);
    leftAngle = AngleData.Angle(mod(AngleData.Var1, 3)==1);
    centerAngle = AngleData.Angle(mod(AngleData.Var1, 3)==2);
    rightAngle  = AngleData.Angle(mod(AngleData.Var1, 3)==0);
    numAngles = size(leftAngle,1);
else
    specificDir = strcat(saveDir, '/Manual/' );
    AngleData = readtable(inputSpreadsheet);
    leftAngle = AngleData.Angle(mod(AngleData.Var1, 3)==1);
    centerAngle = AngleData.Angle(mod(AngleData.Var1, 3)==2);
    rightAngle  = AngleData.Angle(mod(AngleData.Var1, 3)==0);
    numAngles = size(leftAngle,1);
end
[status, msg] = mkdir(saveDir);
[status, msg] = mkdir(specificDir);

%% Plot Raw Hists
rawHists = figure('Position', [500 500 900 300]);
tcl = tiledlayout(1,3);
ax1 = nexttile;
histogram(leftAngle, 15, "Normalization","probability", 'BinWidth',5)
title(strcat("Left Angle"))
ylabel("Frequency")
xlabel("Angle (Degrees)")
xlim([0 105])
xticks(0:15:105)
pbaspect([1 1 1])
ax2 = nexttile;
histogram(centerAngle, "Normalization","probability", 'BinWidth',3)
title(strcat("Center Angle"))
xlim([40 100])
xticks(40:10:100)
xlabel("Angle (Degrees)")
pbaspect([1 1 1])
ax3 = nexttile;
histogram(rightAngle, 15, "Normalization","probability", 'BinWidth',5)
title(strcat("Right Angle"))
xlabel("Angle (Degrees)")
xlim([0 105])
xticks(0:15:105)
pbaspect([1 1 1])
for ax = [ax1 ax2 ax3]
    set(ax, 'linewidth', 2, 'fontweight','bold', 'fontsize',13)
end
title(tcl,strcat("Neu Oscillator ", num2str(bp), " bp, ", num2str(numAngles), " Structures"), 'Interpreter', 'none')
saveas(rawHists, strcat(specificDir, num2str(bp), " bp Raw Histograms"), 'png')

% Plot Left and Right histograms excluding structures with switch angles
% above a given treshold.
switchExclusionAngleTreshold = 110;

leftAngle_strut_correction = leftAngle(centerAngle<switchExclusionAngleTreshold);
centerAngle_strut_correction = centerAngle(centerAngle<switchExclusionAngleTreshold);
rightAngle_strut_correction = rightAngle(centerAngle<switchExclusionAngleTreshold);

leftAngle_strutless = leftAngle(centerAngle>switchExclusionAngleTreshold);
centerAngle_strutless = centerAngle(centerAngle>switchExclusionAngleTreshold);
rightAngle_strutless = rightAngle(centerAngle>switchExclusionAngleTreshold);

numCorrectedStructures = size(leftAngle_strut_correction, 1);
numStrutlessStructures = size(leftAngle_strutless, 1);



if plotCorrection
    correctedHists=figure('Position', [500 500 900 300]);
    tcl2 = tiledlayout(1,3);
    nexttile
    histogram(leftAngle_strut_correction, 15, "Normalization","probability", 'BinWidth',4)
    title(tcl2, strcat("Neu Oscillator Center Strut Correction ", num2str(bp), " bp, ", num2str(numCorrectedStructures), " Structures"), 'Interpreter','none')
    title("Left Angle")
    ylabel("Frequency")
    xlabel("Angle (Degrees)")
    xlim([0 105])
    xticks(0:15:105)
    nexttile
    histogram(centerAngle_strut_correction, 15, "Normalization","probability", 'BinWidth',4)
    title("Center Angle")
    xlabel("Angle (Degrees)")
    xlim([40 100])
    xticks(40:10:100)
    nexttile
    histogram(rightAngle_strut_correction, 15, "Normalization","probability", 'BinWidth',4)
    title("Right Angle")
    xlabel("Angle (Degrees)")
    xlim([0 105])
    xticks(0:15:105)
    saveas(correctedHists, strcat(specificDir,num2str(bp), " bp Corrected Histograms"), 'png')
end

if plotRejects
    strutlessHists=figure('Position', [500 500 900 300]);
    tcl3 = tiledlayout(1,3);
    nexttile
    
    histogram(leftAngle_strutless, 15, "Normalization","probability", 'BinWidth',4)
    title(tcl3, strcat("Neu Oscillator Center Strut Rejects ", num2str(bp), " bp, ", num2str(numStrutlessStructures), " Structures"), 'Interpreter', 'none')
    title("Left Angle")
    ylabel("Frequency")
    xlabel("Angle (Degrees)")
    xlim([0 100])
    xticks(0:15:90)
    nexttile
    histogram(centerAngle_strutless, 15, "Normalization","probability", 'BinWidth',4)
    title("Center Angle")
    xlabel("Angle (Degrees)")
    xlim([50 150])
    xticks(50:15:150)
    nexttile
    histogram(rightAngle_strutless, 15, "Normalization","probability", 'BinWidth',4)
    title("Right Angle")
    xlabel("Angle (Degrees)")
    xlim([0 100])
    xticks(0:15:90)
    saveas(strutlessHists, strcat(specificDir,num2str(bp), " bp Strutless Histograms"), 'png')
end
leftClosedCutoff = 40;
rightClosedCutoff = 40;
rejectionPercent = 100 * (size(leftAngle_strutless,1)/size(leftAngle,1));
% Individual Device Scatter Plots
deviceScatter=figure('Position', [0 0 500 500]);
% tclscatter = tiledlayout(1,2);
% nexttile;
scatter(leftAngle_strut_correction, rightAngle_strut_correction, 'blue', 'DisplayName','Corrected', 'LineWidth',2)
xlabel('Left Angle')
ylabel('Right Angle')
% nexttile;
xlim([0 105])
ylim([0 105])
xticks(0:10:100)
yticks(0:10:100)
title(strcat(num2str(bp), ' bp L vs. R Angles'), 'Interpreter','none')

% xline(leftClosedCutoff, 'r-', 'DisplayName','Left Angle Cutoff')
% yline(rightClosedCutoff, 'r-', 'DisplayName','Right Angle Cutoff')
% scatLgd = legend('Location','southwest');
set(gca, 'linewidth', 2, 'fontweight','bold', 'fontsize',16)
% title(scatLgd, sprintf('Rejection Percentage = %.1f %', rejectionPercent), 'Interpreter','none')
saveas(deviceScatter, strcat(specificDir,num2str(bp), " bp Device Scatter"), 'png')
simpleClosedFraction = sum(leftAngle<38)/size(leftAngle,1);
sprintf('Simple Closed Fraction = %.2f',simpleClosedFraction)
%% Export Data

rawTable = table(leftAngle, centerAngle, rightAngle);
correctedTable = table(leftAngle_strut_correction, centerAngle_strut_correction, rightAngle_strut_correction);
% strutlessTable = table(leftAngle_strutless, centerAngle_strutless, rightAngle_strutless);

% writetable(rawTable, strcat(specificDir,sprintf('%s bp_rawAngles.csv',bp)))
% writetable(correctedTable, strcat(specificDir,sprintf('%s bp_correctedAngles.csv',bp)))
% writetable(strutlessTable, strcat(specificDir,sprintf('%dbp_strutlessAnges.csv',bp)))
%% Gaussian Mixture using Expectation Maximization Fitting (means unconstrained)

if plotMeansUnconstrained
    %% Gaussian Mxiture
    data=leftAngle_strut_correction;
    %get the pdf
    [CdfF,CdfX] = ecdf(data,'Function','cdf');
    BinInfo.rule = 3;
    BinInfo.nbins = 25;  
    binwidth = 5.6;% * * * * * * * * **%bar #** * * * * * * * *
    [~,BinEdge] = internal.stats.histbins(data,[],[],BinInfo,CdfF,CdfX);
    [BinHeight,BinCenter] = ecdfhist(CdfF,CdfX,'edges',BinEdge);
    
    GMModel = fitgmdist(data,2);
    gaussianMixtureEM = figure('Position', [500 500 900 500]);
    bar(BinCenter,BinHeight)
    hold on
    mu1=GMModel.mu(1)
    sigma1=sqrt(GMModel.Sigma(1))
    mu2=GMModel.mu(2);
    sigma2=sqrt(GMModel.Sigma(2));
    a = GMModel.ComponentProportion(1);
    b = GMModel.ComponentProportion(2);
    if mu1<mu2
        closedFraction = a;
        openFraction = b;   
    else
        closedFraction = b;
        openFraction = a;
    end
    x=0:1:100;      %specify the x domain
    y1=a./sqrt(2.*pi.*sigma1.^2).*exp(-(x-mu1).^2./(2.*sigma1.^2));
    y2=b./sqrt(2.*pi.*sigma2.^2).*exp(-(x-mu2).^2./(2.*sigma2.^2));
    y=y1+y2;
    plot(x,y1,'r','LineWidth',3);
    hold on
    plot(x,y2,'g','LineWidth',3);
    hold on
    plot(x,y,'k','LineWidth',1, "Color",'k');
    hold on
    lgd = legend('Angles','G1','G2','Mix');
    title(lgd, {sprintf('Closed fraction = %.2f', closedFraction), sprintf('μ1 = %.1f',mu1), sprintf('μ2 = %.1f',mu2)},'Interpreter', 'none')
    xlabel('Angle (Degrees)')
    ylabel('Frequency')
    xticks([0:10:100])
    title(strcat(num2str(bp), " bp Left Angle Gaussian Mixture (EM), ", num2str(numCorrectedStructures), " Structures"),'Interpreter', 'none')
    saveas(gaussianMixtureEM, strcat(specificDir,num2str(bp), " bp Gaussian Mixture (EM)"), 'png')
    sprintf('Closed fraction = %.2f', closedFraction);
end
%% 2 Gaussian Mixture using Least Squares Fitting (means bounded)

if latches==1
    binSizes = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10];
    as = zeros(1, length(binSizes));
    mus1 = zeros(1, length(binSizes));
    sigmas1 = zeros(1, length(binSizes));
    mus2 = zeros(1, length(binSizes));
    sigmas2 = zeros(1, length(binSizes));
    i=0;
    for binSize = binSizes
        i=i+1;
        % Right Latch, plot Right Angle
        if strcmp(bp{1}(1:6),'000000')
            rightLb = [22, 5, 54, 15, 0, 0];        %uppper bound of 
            rightUb = [32, 8, 56, 16, 1, 1];       %lower bound of mu1,sigma1,mu2,sigma2, A, B
            [a, mu1, sigma1, mu2, sigma2] = plotLSQ(rightAngle_strut_correction, rightLb, rightUb, specificDir, bp, 'right', binSize);
            
        else
        % Left Latch, plot Left Angle
            leftLb = [21, 7, 46, 15, 0, 0];        %uppper bound of mu1,sigma1,mu2,sigma2, A, B
            leftUb = [32, 10, 48, 16, 1, 1];       %lower bound of mu1,sigma1,mu2,sigma2, A, B
            [a, mu1, sigma1, mu2, sigma2] = plotLSQ(leftAngle_strut_correction, leftLb, leftUb, specificDir, bp, 'left', binSize);
        end
        as(i) = a;
        mus1(i) = mu1;
        sigmas1(i) = sigma1;
        mus2(i) = mu2;
        sigmas2(i) = sigma2;
    end
    fittedParamsTable = table(binSizes', as', mus1', sigmas1', mus2', sigmas2', ...
        'VariableNames', {'BinSize', 'A', 'Mu1', 'Sigma1', 'Mu2', 'Sigma2'});
    writetable(fittedParamsTable, strcat(startingDir, "/Fitted Params vs Bin Size.xlsx"), 'Sheet', bp);
end
%% 3 Gaussian Mixture using Least Squares Fitting (means bounded)

if latches==2
    % lb = [18, 3, 45, 13, 72, 4, 0, 0];            %uppper bound of 
    % ub = [23, 7, 55, 19, 84, 12, 1, 1];       %lower bound of mu1,sigma1,mu2,sigma2, mu3, sigma3, A, B
    
    lb = [0, 21, 7, 0, 45, 13, 0, 69, 3];            %lower bound of 
    ub = [1, 30, 9, 1, 50, 20, 1, 84, 14];       %upper bound of A, mu1, sigma1, B, mu2, sigma2, C, mu3, sigma3
    
    a=leftAngle_strut_correction;
    % * * * * * * * * **%to here** * * * * * * * *
    %get the pdf
    [CdfF,CdfX] = ecdf(a,'Function','cdf');
    BinInfo.rule = 3;
    BinInfo.nbins = 25;  
    % binwidth = 5.6;% * * * * * * * * **%bar #** * * * * * * * *
    [~,BinEdge] = internal.stats.histbins(a,[],[],BinInfo,CdfF,CdfX);
    [BinHeight,BinCenter] = ecdfhist(CdfF,CdfX,'edges',BinEdge);
    % save('Testdataforfitting2G.mat','BinHeight','BinCenter')
    %% 
    
    %get the mu sigma by transfering the original problem into optimization problem
    xopt=sol_opt4(BinHeight,BinCenter, lb, ub);
    %% 
    
    %plot the results
    leftGaussianMixtureLSQ = figure('Position', [500 500 900 500]);
    bar(BinCenter,BinHeight)
    hold on
    mu1=xopt(2);
    sigma1=xopt(3);
    mu2=xopt(5);
    sigma2=xopt(6);
    mu3=xopt(8);
    sigma3=xopt(9);
    a = xopt(1);
    b = xopt(4);
    c = xopt(7);
    
    x=0:1:180;      %specify the x domain
    y1=a./sqrt(2.*pi.*sigma1.^2).*exp(-(x-mu1).^2./(2.*sigma1.^2));
    y2=b./sqrt(2.*pi.*sigma2.^2).*exp(-(x-mu2).^2./(2.*sigma2.^2));
    y3=c./sqrt(2.*pi.*sigma3.^2).*exp(-(x-mu3).^2./(2.*sigma3.^2));
    y=y1+y2+y3;
    
    
    plot(x,y1,'r','LineWidth',3);
    hold on
    plot(x,y2,'g','LineWidth',3);
    hold on
    plot(x,y3,'b','LineWidth',3);
    hold on
    plot(x,y,'k','LineWidth',3);
    hold on
    lgd = legend('Angles','G1','G2','G3','Mix', 'Location','best');
    % title(lgd, {sprintf('Closed fraction = %.2f', a), sprintf('a = %.2f, μ1 = %.1f, sig1 = %.1f',a,mu1,sigma1), ...
    %     sprintf('b = %.2f, μ2 = %.1f, sig2 = %.1f',b,mu2,sigma2),sprintf('c = %.2f, μ3 = %.1f, sig3 = %.1f',c,mu3,sigma3)})
    title(lgd, {sprintf('G1: a = %.2f, mu1 = %.1f, sigma1 = %.1f',a, mu1, sigma1), ...
        sprintf('G2: a = %.2f, mu1 = %.1f, sigma1 = %.1f',b, mu2, sigma2),...
        sprintf('G3: a = %.2f, mu1 = %.1f, sigma1 = %.1f',c, mu3, sigma3)})
    xlabel('Angle (Degrees)')
    ylabel('Frequency')
    xlim([0 110])
    xticks(0:10:100)
    % title(strcat(num2str(bp), " bp Left Angle (LSQ), ", num2str(numCorrectedStructures), " Structures"), 'Interpreter','none')
    title(strcat("Left Angle (",bp, " N =", num2str(numCorrectedStructures), " Structures)"), 'Interpreter','none')
    set(gca, 'linewidth', 2, 'fontweight','bold', 'fontsize',13)
    saveas(leftGaussianMixtureLSQ, strcat(specificDir,num2str(bp), " bp Left Gaussian Mixture (LSQ)"), 'png')
end
%%
if latches==2
    % lb = [18, 3, 45, 13, 72, 4, 0, 0];            %uppper bound of 
    % ub = [23, 7, 55, 19, 84, 12, 1, 1];       %lower bound of mu1,sigma1,mu2,sigma2, mu3, sigma3, A, B
    
    lb = [0, 21, 7, 0, 45, 13, 0, 69, 3];            %lower bound of 
    ub = [1, 30, 9, 1, 50, 20, 1, 84, 14];       %upper bound of A, mu1, sigma1, B, mu2, sigma2, C, mu3, sigma3
    
    a=rightAngle_strut_correction;
    % * * * * * * * * **%to here** * * * * * * * *
    %get the pdf
    [CdfF,CdfX] = ecdf(a,'Function','cdf');
    BinInfo.rule = 3;
    BinInfo.nbins = 25;  
    % binwidth = 5.6;% * * * * * * * * **%bar #** * * * * * * * *
    [~,BinEdge] = internal.stats.histbins(a,[],[],BinInfo,CdfF,CdfX);
    [BinHeight,BinCenter] = ecdfhist(CdfF,CdfX,'edges',BinEdge);
    % save('Testdataforfitting2G.mat','BinHeight','BinCenter')
    %% 
    
    %get the mu sigma by transfering the original problem into optimization problem
    xopt=sol_opt4(BinHeight,BinCenter, lb, ub);
    %% 
    
    %plot the results
    rightGaussianMixtureLSQ = figure('Position', [500 500 900 500]);
    bar(BinCenter,BinHeight)
    hold on
    mu1=xopt(2);
    sigma1=xopt(3);
    mu2=xopt(5);
    sigma2=xopt(6);
    mu3=xopt(8);
    sigma3=xopt(9);
    a = xopt(1);
    b = xopt(4);
    c = xopt(7);
    
    x=0:1:180;      %specify the x domain
    y1=a./sqrt(2.*pi.*sigma1.^2).*exp(-(x-mu1).^2./(2.*sigma1.^2));
    y2=b./sqrt(2.*pi.*sigma2.^2).*exp(-(x-mu2).^2./(2.*sigma2.^2));
    y3=c./sqrt(2.*pi.*sigma3.^2).*exp(-(x-mu3).^2./(2.*sigma3.^2));
    y=y1+y2+y3;
    
    
    plot(x,y1,'r','LineWidth',3);
    hold on
    plot(x,y2,'g','LineWidth',3);
    hold on
    plot(x,y3,'b','LineWidth',3);
    hold on
    plot(x,y,'k','LineWidth',3);
    hold on
    lgd = legend('Angles','G1','G2','G3','Mix', 'Location','best');
    % title(lgd, {sprintf('Closed fraction = %.2f', a), sprintf('a = %.2f, μ1 = %.1f, sig1 = %.1f',a,mu1,sigma1), ...
    %     sprintf('b = %.2f, μ2 = %.1f, sig2 = %.1f',b,mu2,sigma2),sprintf('c = %.2f, μ3 = %.1f, sig3 = %.1f',c,mu3,sigma3)})
    title(lgd, {sprintf('G1: a = %.2f, mu1 = %.1f, sigma1 = %.1f',a, mu1, sigma1), ...
        sprintf('G2: b = %.2f, mu2 = %.1f, sigma2 = %.1f',b, mu2, sigma2),...
        sprintf('G3: c = %.2f, mu3 = %.1f, sigma3 = %.1f',c, mu3, sigma3)})
    xlabel('Angle (Degrees)')
    ylabel('Frequency')
    xlim([0 110])
    xticks(0:10:110)
    % title(strcat(num2str(bp), " bp Left Angle (LSQ), ", num2str(numCorrectedStructures), " Structures"), 'Interpreter','none')
    title(strcat("Right Angle (",bp, ", N =", num2str(numCorrectedStructures), " Structures)"), 'Interpreter','none');
    legend('Location', 'northwest')
    set(gca, 'linewidth', 2, 'fontweight','bold', 'fontsize',13)
    saveas(rightGaussianMixtureLSQ, strcat(specificDir,num2str(bp), " bp Right Gaussian Mixture (LSQ)"), 'png')
end

% % ylim([0 0.06]);
% sprintf('μ1 = %.2f', mu1);
% sprintf('μ2 = %.2f', mu2);
if saveClosedFrac
    if ML
        dlmwrite('MLClosedFrac.csv',[bp a],'delimiter',',','-append')
    else
        dlmwrite('ManualClosedFrac.csv',[bp a],'delimiter',',','-append');
    end    
end

disp('Right > 90°:')
find(rightAngle>90)*3
end
function [a, mu1, sigma1, mu2, sigma2] = plotLSQ(angleData, lb, ub, specificDir, bp, side, binSpacing)
    a=angleData;
    % * * * * * * * * **%to here** * * * * * * * *
    %get the pdf
    [CdfF,CdfX] = ecdf(a,'Function','cdf');
    BinInfo.rule = 3;
    BinInfo.nbins = 22;  
    manualBins = 0:binSpacing:100;
    % binwidth = 5.6;% * * * * * * * * **%bar #** * * * * * * * *
    [~,BinEdge] = internal.stats.histbins(a,[],[],BinInfo,CdfF,CdfX);
    [BinHeight,BinCenter] = ecdfhist(CdfF,CdfX,'edges',manualBins);
    % save('Testdataforfitting2G.mat','BinHeight','BinCenter')
    %% 

    %get the mu sigma by transfering the original problem into optimization problem
    xopt=twoGaussMixMinSquare(BinHeight,BinCenter, lb, ub);
    %% 

    %plot the results
    gaussianMixtureLSQ = figure('Position', [500 500 900 500], 'visible','off');
    bar(BinCenter,BinHeight)
    hold on
    mu1=xopt(1);
    sigma1=xopt(2);
    mu2=xopt(3);
    sigma2=xopt(4);
    a = xopt(5);
    b = xopt(6);

    x=0:1:180;      %specify the x domain
    y1=a./sqrt(2.*pi.*sigma1.^2).*exp(-(x-mu1).^2./(2.*sigma1.^2));
    y2=b./sqrt(2.*pi.*sigma2.^2).*exp(-(x-mu2).^2./(2.*sigma2.^2));
    y=y1+y2;


    plot(x,y1,'r','LineWidth',3);
    hold on
    plot(x,y2,'g','LineWidth',3);
    hold on
    plot(x,y,'k','LineWidth',3);
    hold on
    lgd = legend('Angles','G1','G2','Mix');
    title(lgd, {sprintf('Closed fraction = %.2f', a), sprintf("μ1 = %.1f, σ1 = %.1f", mu1, sigma1), sprintf("μ2 = %.1f, σ2 = %.1f", mu2, sigma2)})
    xlabel('Angle (Degrees)')
    ylabel('Frequency')
    xlim([0 100])
    xticks([0:10:100])
    if side=="right"
        title(strcat("Right Angles ", num2str(bp), " bp Gaussian Mixture (LSQ), ", num2str(size(angleData,1)), " Structures"), 'Interpreter','none')
    else
        title(strcat("Left Angles ", num2str(bp), " bp Gaussian Mixture (LSQ), ", num2str(size(angleData,1)), " Structures"), 'Interpreter','none')
    end
    % fittedParams = [a, mu1, sigma1, mu2, sigma2];
    set(gca, 'linewidth', 2, 'fontweight','bold', 'fontsize',16)
    saveas(gaussianMixtureLSQ, strcat(specificDir,num2str(bp), "bp (LSQ) Bin spacing ", num2str(binSpacing)), 'png')
end