% Default options of the b-Bayesian transdimensional inversion
% beta is the GR parameter, the b-value is b=beta/ln(10)
% mu and sigma describe the detection function, i.e.,
%     q(m)=0.5+0.5*erf((m-mu)/(sqrt(2)*sigma))
function Opt=Config(Opt)
% ============ Default values ============
D.deltaBin=0.1;			% Magnitude resolution of the catalog (bins centred on the rounded values)
D.nT=60;			    % Number of time bins of the posterior
D.nIt=2e5;	    		% Total number of iterations (e.g., 5e6-2e7)
D.nBurn=2e4;			% Burn-in iterations (e.g., 40-50% of nIt | ≈10–20 × nStd)
D.nThin=25;			    % The posterior is stored every nThin iterations
D.nStd=2e3;			    % The proposal steps are adapted every nStd iterations
D.nWin=D.nStd/2;	    % Acceptance rates are monitored every nWin iterations
% The prior should be adjusted when applying a new catalogue
D.betaLim=[0.5 2]*log(10);  % Uniform prior of beta or b*ln(10)
D.muLim=[0 4];			    % Uniform prior of mu
D.sigmaLim=[1e-3 0.5];		% Uniform prior of sigma
D.beta0=1.0*log(10);	% Initial beta
D.mu0=1;			    % Initial mu
D.sigma0=0.3;			% Initial sigma
% Grids and moving
D.betaStd=0.1;			% Proposal step of the beta moves
D.muStd=0.1;			% Proposal step of the mu moves
D.sigmaStd=0.05;		% Proposal step of the sigma moves
D.betaStdBirth=0.4;		% Proposal step of beta for a birth
D.muStdBirth=0.3;		% Proposal step of mu for a birth
D.sigmaStdBirth=0.1;    % Proposal step of sigma for a birth

D.dBeta=0.01;			% Spacing of the posterior grid of beta
D.dMu=0.01; 			% Spacing of the posterior grid of mu
D.dSigma=0.005;			% Spacing of the posterior grid of sigma

D.maxDisc=50;			% Maximum number of Temporal-Discontinuities
D.nMinSeg=50;			% Minimum number of events per segment
D.nDisc0=[8 15];		% Range of the number of discontinuities of the initial model
D.tStd0=0.5;			% Initial standard deviation of the time moves (input time unit)
D.fit0=true;			% Initialise the chain on the maximum likelihood FMD of the catalog
D.adapt=true;			% Adapt the proposal steps during the burn-in, then freeze them
D.seed=1;			    % Random seed of the run
D.verbose=true;			% Print the inversion output
% ============ User values ============
if nargin<1||isempty(Opt)
	Opt=D;
	return
end
f=fieldnames(Opt);
for i=1:numel(f)
	if isfield(D,f{i})
		D.(f{i})=Opt.(f{i});
	else
		warning('Unknown option %s is ignored',f{i});
	end
end
Opt=D;
% ============ Consistency checks ============
if Opt.nBurn>=Opt.nIt
	error('nBurn must be smaller than nIt');
end
if Opt.nMinSeg<1
	error('nMinSeg must be positive');
end
if Opt.maxDisc<1
	error('maxDisc must be positive');
end
if mod(Opt.nStd,Opt.nWin)~=0
	warning('nStd should be a multiple of nWin, otherwise the proposal adaptation is skipped');
end
end
