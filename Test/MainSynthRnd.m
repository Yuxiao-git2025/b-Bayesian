% Randomised synthetic test of the b-Bayesian temporal inversion
% A catalog is generated with a number of segments
% random b, mu and sigma, random segment boundaries and random rates, then
% the inversion is compared with the true model segment by segment
% The b-value of two adjacent segments is forced to differ by at least 0.15,
% otherwise the change is not resolvable for the number of events
% Xiao Yu., 2026/12
% Outlook: Currently, a complete Bayesian framework has been established 
% following the method of Laporte et al., and further exploration could 
% consider 3D b-values (longitude/latitude/depth), among other factors
clc; close all;

% ============ Settings ============
Neve=500;			% Approximate number of events per segment
T=500;				% Total time span of the catalog
nT=80;				% Number of time bins of the posterior
nIt=2e5;			% Number of iterations of the inversion
nBurn=2e4;			% Burn-in iterations

% ============ Ranges of the random model ============
bLim=[0.6 1.8];			% Range of the b-value
muLim=[1.0 1.5];		% Range of the 50% detection magnitude
sigLim=[0.10 0.30];		% Range of the detection width
dBMin=0.15; 			% Minimum b-value difference between two adjacent segments
sd=randi(1e1);			% Seed of the realisation, printed for a later repetition
fprintf('[Random-Seed]: %d\n',sd);
rng(sd);
nCut=randi([8 15]);

% ============ Random catalog ============
w=0.6+0.8*rand(1,nCut);
tEdge=[0 cumsum(w)/sum(w)*T];
dT=diff(tEdge);
b=bLim(1)+diff(bLim)*rand(1,nCut);
for j=2:nCut
	nTry=0;
	while abs(b(j)-b(j-1))<dBMin&&nTry<200
		b(j)=bLim(1)+diff(bLim)*rand;
		nTry=nTry+1;
	end
end
mu=muLim(1)+diff(muLim)*rand(1,nCut);
sig=sigLim(1)+diff(sigLim)*rand(1,nCut);
rate=Neve./dT;
[time,mag,Truth]=cal_SynthCatalog(tEdge,b,mu,sig,rate,0.1,sd);
fprintf('[Simulated-Catalog]: %d events; %d segments\n\n',numel(mag),nCut);
fprintf('[Do Inversion...]\n')
% ============ Inversion ============
Opt=Config();
Opt.deltaBin=0.1; Opt.nT=nT; Opt.nIt=nIt; Opt.nBurn=nBurn;
Opt.nThin=20; Opt.nStd=5e3; Opt.nWin=2.5e3; Opt.seed=sd+1;
Post=cal_bvalueBayes(time,mag,Opt);
Prof=cal_BayesProfile(Post);
tEdgeL=tEdge-Post.tOffset;	% The chain time starts at the first event

% ============ Segment by segment comparison ============
dtBin=T/nT;
bE=nan(1,nCut); bL=nan(1,nCut); bH=nan(1,nCut);
muE=nan(1,nCut); muL=nan(1,nCut); muH=nan(1,nCut);
sgE=nan(1,nCut); sgL=nan(1,nCut); sgH=nan(1,nCut);
for j=1:nCut
	idx=Prof.t>tEdgeL(j)+0.5*dtBin&Prof.t<tEdgeL(j+1)-0.5*dtBin;
	if ~any(idx)
		idx=Prof.t>=tEdgeL(j)&Prof.t<tEdgeL(j+1);
	end
	bE(j)=median(Prof.b(idx));
	bL(j)=median(Prof.bLo(idx,1));
	bH(j)=median(Prof.bHi(idx,1));
	muE(j)=median(Prof.mu(idx));
	muL(j)=median(Prof.muLo(idx,1));
	muH(j)=median(Prof.muHi(idx,1));
	sgE(j)=median(Prof.sigma(idx));
	sgL(j)=median(Prof.sigmaLo(idx,1));
	sgH(j)=median(Prof.sigmaHi(idx,1));
end
errB=bE-b;
errM=muE-mu;
errS=sgE-sig;


%% ============ Figures ============
cal_PlotBayesSynth(b,bE,bL,bH,mu,muE,muL,muH,sig,sgE,sgL,sgH);

%%
cal_PlotBayes(Post,Prof,'plot',Truth);
