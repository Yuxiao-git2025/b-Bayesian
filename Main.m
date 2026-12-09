%           Main script of the b-Bayesian temporal inversion
% The number and the times of the temporal changes of b, mu and sigma are
% inverted with a reversible-jump McMC, then the marginal posterior
% profiles are computed and plotted
clc; close all;

% ============ Input catalog ============
S=load('Test/CataZPP.mat');
time=S.time;			% Time in days from the first event
mag=S.mag;			    % Magnitudes rounded to 0.01
time=time(10000:15000-1);
mag=mag(10000:15000-1);
% Time window of the analysis, [] means the full catalog
tWin=[];
if ~isempty(tWin)
	ok=time>=tWin(1)&time<=tWin(2);
	time=time(ok);
	mag=mag(ok);
end
% ============ Options of the inversion ============
Opt=Config();
Opt.nThin=10;
Opt.deltaBin=0.01;		% Magnitude resolution of this catalog
Opt.nT=60;			    % Number of time bins of the posterior profiles
Opt.nIt=2e5+2e4;	    % Total number of iterations (5e6 to 2e7 for a production run)
Opt.nBurn=2e4;		    % Burn-in iterations
% ============ Inversion ============
Post=cal_bvalueBayes(time,mag,Opt);
Prof=cal_BayesProfile(Post);

% ============ Outputs ============
% save(fullfile('Output','Post_ZPP_5000.mat'),'Post','Prof');

%% ============ Figures ============
[fh,fhMap]=cal_PlotBayes(Post,Prof,'plot');

%% Save Figures
if ~isempty(fh)
	exportgraphics(fh,fullfile('plot','Fig1.png'),'Resolution',300);
end
exportgraphics(fhMap,fullfile('plot','Fig2.png'),'Resolution',300);
