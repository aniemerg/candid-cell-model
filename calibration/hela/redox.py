"""Freeze an outcome-exposed cross-platform LDH/Peredox extrapolation."""
from runs.hela.redox import apparent_equilibrium, peredox_ps
from .measures import FROZEN, DATA, write, write_json, digest

RATIOS=(.01,.1,1.,5.,10.,50.,100.,1000.)
# Assume a common proton-linked transport partition, no endogenous
# substrate or other redox flux, complete relaxation by 10 minutes.
SCENARIOS={"bath_pH":(7.2,35.), "acidic":(7.,35.), "alkaline":(7.4,35.),
           "temperature":(7.2,37.)}


def predict(ratios=RATIOS):
    for name,(ph,temperature) in SCENARIOS.items():
        k=apparent_equilibrium(ph,temperature)
        for lp in ratios:
            yield dict(model=name,ratio=lp,lactate_mM=10.*lp/(1.+lp),
                       pyruvate_mM=10./(1.+lp),assumed_cytosol_pH=ph,constant_C=temperature,
                       r_free=k*lp, lifetime_ps=peredox_ps(k*lp))


def forecast(folder=FROZEN/"redox"):
    write(folder/"response.csv",predict())
    write_json(folder/"settings.json",dict(
        measurement="Chornyi et al. Fig 1A cytosolic HeLa Peredox lifetime after 10 min, "
                    "10 mM lactate + pyruvate, no glucose. External ratio approximates intracellular.",
        source="https://doi.org/10.1016/j.freeradbiomed.2023.06.020",
        primary="bath_pH",
        comparison="Predict absolute ps with no rescaling, plus normalized response "
                   "relative to own lowest and highest dose. Show MAE, bias and RMSE "
                   "across equal doses. For a sensitivity subtract the low-dose offset. "
                   "If labels differ use the source ratios in the same frozen equations.",
        scope="Cross-platform. The extraction agent saw an automated description of "
              "approximate endpoints and ratio labels. Means unextracted before lock. "
              "No independent claim. Constant from 35 C, experiment 37 C. Unmeasured pHi.",
        provenance=digest(DATA/"redox/held.md"),response_sha256=digest(folder/"response.csv")))


if __name__=="__main__":
    forecast()
