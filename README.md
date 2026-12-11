# Endemic model of smallpox in Australia following the 1789 epidemic

We used a stochastic S–E–I–R compartmental model to simulate the spread of smallpox throughout Australia following its introduction in Sydney in 1789. The model incorporates natural births and deaths, both set to 40 per 1,000 individuals per year, to account for demographic turnover and the potential for endemic persistence.

The model is coded in Fortran (`End_1.f90`) and consists of the following main components:

1. Model initialisation – Defines the population structure, epidemiological parameters, movement probabilities and distance-decay function across 592 patches.

2. Disease transmission – Stochastic exposure of susceptible individuals (S → E) within each patch using an adaptive tau-leaping method.

3. Disease progression – Transitions from exposed to infectious (E → I) and infectious to recovered (I → R) or deceased (I → D). Latent and infectious periods follow gamma distributions.

4. Movement – Movement of susceptible, exposed and recovered individuals between patches and back to their home patches. Infectious individuals do not move.

5. Natural births and deaths – Stochastic natural births and deaths associated with the susceptible and recovered compartments.

## Additional data required

- Q.txt – A 592 × 592 matrix of estimated directional movement probabilities between patches.
- Area.txt – A vector containing the area of each patch.
- Populations.txt – A vector of estimated pre-colonial populations for each patch.
- Coord.txt – A matrix containing the longitude and latitude of each patch.
- Pref.txt – A vector of additional destination-patch preferences.

## Adjusting parameters

λ (line 125) - Distance-decay parameter controlling the reduction in movement probability with increasing distance. 
  
ε (line 128) - Weighting parameter allowing movement between patches without established connections in baseline connectivity matrix.

a, b (line 135) - Found in the definition of μ, controls the average frequency of inter-group interactions for trade (a per year) and ceremony (b per 2 years).

ur (line 538) - Number of realisations.  Default set to 1000.

L (line 538) - Maximum simulation duration in days.  Default set to 25,000 days.

## Model output

Each realisation records the daily number of exposed and infectious individuals and cumulative disease-induced deaths within each patch. 
