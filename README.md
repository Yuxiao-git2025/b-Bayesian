# b-Bayesian

<img width="1350" height="450" alt="Fig1" src="https://github.com/user-attachments/assets/c34670ce-044e-44e8-94db-b7b2575bd04b" />
<img width="1319" height="700" alt="Fig2" src="https://github.com/user-attachments/assets/bee03be9-18ac-466e-bf73-7b837a5127e7" />
<img width="1150" height="685" alt="Fig3" src="https://github.com/user-attachments/assets/a4adaf73-82a6-413a-856f-8d9202cf3002" />

```matlab

[Random-Seed]: 8
[Simulated-Catalog]: 7013 events; 14 segments

[Do Inversion...]
[b-Bayesian]: 
	Events: 7013
	Mag-Bins: 44
	Time-Bins: 80
[Stationary]: b=1.05  μ=1.34  σ=0.30
[Priors]: β=[1.2 4.6]  μ=[0.0 4.0]  σ=[0.001 0.500]

[Do Samplings...]
[Final]:
	Spend: 11.4 (sec)
	Samples: 9000
[Segments]: 14
```

# b-Bayesian: temporal b-value and detectability from earthquake catalogs

Implementation of the transdimensional Bayesian inversion of the temporal
b-value, the magnitude of completeness and the detection width of a seismic
catalog. The code follows the binned reversible-jump McMC version of
Laporte et al. (2025).

The inversion does not need a completeness magnitude and does not use moving
windows: the number and the times of the changes are inferred from the data,
together with the uncertainty of every parameter.

## Method

### Magnitude distribution

The frequency-magnitude distribution of one segment is a Gutenberg-Richter law
multiplied by an error-function detection model:

    p(m) = q(m) * beta * exp(-beta * (m - M0)) / K,    m >= M0
    q(m) = 0.5 + 0.5 * erf((m - mu) / (sqrt(2) * sigma))

M0 is the lower edge of the first magnitude bin and K is the normalisation
constant, which has a closed form because the error function is integrable
against the exponential. mu is the magnitude at which half of the events are
detected and sigma the sharpness of the transition; the classical completeness
magnitude corresponds roughly to mu + sigma.

### Binned magnitudes

Catalog magnitudes are rounded (e.g. to 0.1). Instead of treating them as exact
values, the likelihood integrates the model over each magnitude bin:

    P(k) = integral over bin k of p(m) dm

This integral is analytical. The log-likelihood of a segment is then the sum
over the magnitude bins of the number of events times log(P(k)). Two
consequences:

- the rounding of the catalog does not bias mu and sigma, which matters when
  sigma is small,
- the cost of one likelihood evaluation depends on the number of magnitude bins
  (a few tens), not on the number of events, because the events enter only
  through their histogram.

### Temporal model

The catalog is cut into segments by an unknown number of temporal
discontinuities. Inside each segment beta, mu and sigma are constant. The
number and the times of the discontinuities are unknowns, so the posterior is
transdimensional:

    p(Omega, T | d) proportional to p(T) * p(Omega | T) * p(d | Omega, T)

Uniform priors are used for the three parameters of every segment and a uniform
prior for the time of every discontinuity.

### Reversible-jump McMC

The posterior is sampled with a reversible-jump McMC algorithm. At each
iteration one of the following moves is proposed:

- perturbation of one parameter of one segment (beta, mu or sigma),
- move of one discontinuity (its time is shifted),
- birth of a discontinuity (a segment is split),
- death of a discontinuity (two segments are merged).

The acceptance probability follows the Metropolis-Hastings rule, with the
prior ratio, the likelihood ratio and the proposal ratio of the birth and death
moves. A minimum number of events per segment is imposed to avoid isolating a
few events. The proposal steps are adapted during the burn-in and then frozen.
The chain is initialised on the maximum likelihood fit of the stationary
distribution.

### Posterior products

For every stored model, each segment increments the histograms of beta, mu and
sigma over the time intervals that it covers. Normalising each time interval
gives the marginal posterior profiles p(b | t), p(mu | t) and p(sigma | t), from
which medians and credible intervals are computed. The number of stored models
whose temporal model has a discontinuity in a given interval gives the
probability of a change there.

## Advantages

- No completeness magnitude is chosen and no event is discarded: the whole
  frequency-magnitude distribution is used, including the events below Mc.
- No moving window and no parametrisation of the temporal variations: the
  number and the positions of the changes are estimated from the data, with an
  automatic parsimony (Bayesian evidence) that avoids overfitting.
- The complete posterior is returned, so the uncertainties, the trade-offs
  between b and the detection parameters, and the probability of a change are
  available, not only a point estimate.
- The binned likelihood removes the bias that the rounded magnitudes introduce
  on mu and sigma.
- The likelihood is computed on magnitude histograms, so the cost per iteration
  grows with the number of magnitude bins and segments, not with the catalog
  size.
- The detection parameters are inverted jointly with b, which separates a true
  change of b from a change of the network detectability.

## Reference

Laporte, M., Durand, S., Bodin, T., Gardonio, B., & Marsan, D. (2025).
b-Bayesian: the full probabilistic estimate of b-value temporal variations for
non-truncated catalogs. Journal of Geophysical Research: Solid Earth, 130,
e2024JB029973. https://doi.org/10.1029/2024JB029973

A longer description of the model and of the algorithm is given in
`doc/b-Bayesian_method.pdf`.

