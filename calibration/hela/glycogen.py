"""Forecast glucose restoration after overnight depletion, Leippe Fig S2.

RLU is assumed proportional to glycogen per well. A separate ratio after
subtraction of the zero-added-glucose condition removes an unknown constant.
Cell number before versus after attachment and the exact clock are unknown.
"""
from dataclasses import replace

from runs.hela.cell import Cell,CellConfig,Condition,s,met
from .measures import DATA,FROZEN,digest,write,write_json

LOCK=FROZEN/"glycogen"
DOSES=(0.,5.,10.,15.,20.)
NUMBERS=(40000,50000)
HOURS=(12.,16.,24.)
# 0.1 mL is a 96-well scenario, not a reported assay volume. Compare
# with a larger volume and replenishment. Serum nutrients beyond glucose
# are not included. Relative glycogen curve is the primary prediction.
SETUPS={"plate":(.1,True,.12,0.),"large":(.2,True,.12,0.),"buffered":(.1,False,.12,0.),
        "slow":(.1,True,.05,0.),"fast":(.1,True,.25,0.),"carryover":(.1,True,.12,.5)}


def timecourse(seed,dose,volume,batch,k,carry):
    p=met.Parameters(initial_glycogen_pg=.17,synthesis_h=k)
    c=Cell(CellConfig(well=s.Exposure(initial_cells=seed,medium_ml=volume),
                      metabolism=p,finite_glucose=batch,finite_organic_acids=batch))
    # A fresh inoculum with measured depletion of the glycogen store.
    # Adenylates, enzymes and other metabolites start at reference levels.
    # The separate withdrawal trace tests continuous adaptation.
    return c.integrate(HOURS,Condition(glucose_mM=dose+carry),rtol=1.e-6).rows()


def forecast(folder=LOCK):
    results=[]
    for name,setup in SETUPS.items():
        for seed in NUMBERS:
            grid={dose:timecourse(seed,dose,*setup) for dose in DOSES}
            for i,hours in enumerate(HOURS):
                for n_model in ("growing","fixed"):
                    mass={d:t[i]["glycogen_pg"]*(t[i]["cells"] if n_model=="growing" else seed)
                          for d,t in grid.items()}
                    for d,trace in grid.items():
                        r=trace[i]
                        results.append(dict(scenario=name,initial_cells=seed,glucose_added_mM=d,
                            time_h=hours,number_scaling=n_model,actual_cells_model=r["cells"],
                            remaining_glucose_mM=r["glucose_mM"],glycogen_pg=r["glycogen_pg"],
                            glycogen_well_pg=mass[d],relative_to_20=mass[d]/mass[20.],
                            normalized_contrast=(mass[d]-mass[0.])/(mass[20.]-mass[0.]),
                            energy_charge=r["energy_charge"],min_pool=r["min_metabolites_fmol"]))
            print(name,seed,[(d,round(t[1]["glycogen_pg"],2)) for d,t in grid.items()],flush=True)
    write(folder/"prediction.csv",results)
    write_json(folder/"settings.json",dict(
        source="https://doi.org/10.1021/acsomega.4c04190 Fig S2. HeLa CCL-2 replated "
               "after overnight starvation, measured RLU after overnight recovery. Quadruplicate wells.",
        primary="plate",hours=16.,number_scaling="growing",scenarios=SETUPS,
        assumptions="Volume mL, finite glucose and acids, glycogen refill parameter per h, "
                    "extra glucose mM. Replated cells carry .17 pg basal glycogen from Fig 3A. "
                    "Other amounts reset to the fed preparation. No serum correction in primary.",
        metric="MAE of RLU relative to 20 mM, omit the normalizing dose. Also report MAE on "
               "(RLU−RLU0)/(RLU20−RLU0) at 5/10/15 per seed count. Compare linear ramp, "
               "step to plateau, and Michaelis with 5 mM half-point. Relative dose shapes only.",
        exposure="Figure 3B partial exposure, source endpoints available. S2 values unextracted.",
        source_sha256=digest(DATA/"glycogen/glycogen.csv"),prediction_sha256=digest(folder/"prediction.csv")))


if __name__=="__main__":
    forecast()
