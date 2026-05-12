# Smallpox-endemic
Endemic model of smallpox in Australia from 1789 epidemic

We used a standard S-E-I-R compartment model to simulate the spread of smallpox throughout the country starging in Sydney in 1789.  This is an endemic model, so it incoudes natural birth and death rates.  In this case, set to 40 births per 1,000 individuals per year and 40 deaths per 1,000 individuals per year.

The model consists of 6 main components coded in Matlab.

1 - End.m    -- the outer function which controls all of the main parameters for the model

2 - Middle.m -- the middle function facilitates the various stochastic events

3 - Spread.m        -- Event:  I --> E  infectious to exposed individual in each patch


4 - RecoverDeath.m  -- Events: E --> I  exposed to infectious & I --> R infectious to recovered


5 - Movement.m      -- Event:  Movement out for S,E,R and return to home patch S,E,R  I does not move


6 - Naturalbirthdeath.m -- Event: natural births and natural deaths

Additional data required.

Q_Estimate.mat          -- a matrix of the estimated probability distribution for preferred directions of movement

Tindale.mat             -- a matrix of the locations for each of the 592 patches in the model corresponding to language groups

Population_Estimate.mat -- a vector of the estimated pre-colonial population for each patch in the model.

PatchProbs.mat          -- a vector of additional patch node preferences (probabilities)
