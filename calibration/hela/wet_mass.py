"""Transfer HeLa dry-mass trajectories to a separate Coulter size assay."""
import math

import numpy as np

from runs.hela.context import WHOLE_CELL_PL
from runs.hela.population import Population, effective_density, volume_pl
from .growth import tracks
from .measures import DATA,FROZEN,read,write,write_json,digest

SOURCE=DATA/"biomass"
AXIS=SOURCE/"coulter_2024_axis.csv"
LOCK=FROZEN/"wet_mass"
DENSITY=1.06 # assumed g/cm³ = ng/pL, used by the source
LIMITS=DENSITY*volume_pl([9.,24.])


def bins():
    return np.array([float(r["wet_mass_ng_axis"]) for r in read(AXIS)])


def population(mode="balanced"):
    cells=tracks("development")[0]+tracks("reserved")[0]
    return Population.from_anchors([c.anchor for c in cells],[c.division for c in cells],mode)


def summaries(x,p):
    mean=float(x@p)
    return dict(mean_ng=mean,cv=math.sqrt(float((x-mean)**2@p))/mean,
                **{f"p{n}_ng":float(x[np.searchsorted(p.cumsum(),.01*n)]) for n in (10,25,50,75,90)},
                tail_below_2ng=float(p[x<2.].sum()),tail_above_45ng=float(p[x>4.5].sum()))


def forecast(folder=LOCK):
    plans={
        "reference":("balanced",WHOLE_CELL_PL*DENSITY),
        "NoRI":("balanced",250./effective_density()*DENSITY),
        "suspension":("balanced",1.16*DENSITY),
        "brightfield":("balanced",250./194.*DENSITY),
        "mean_conditioned":("balanced",3.14),
        "time_matched":("matched_duration",3.14),
        "common_cycle":("timer",3.14),
        "common_birth":("no_birth_variation",3.14),
    }
    x=bins()
    profiles,summary=[],[]
    for model,(growth,mean) in plans.items():
        pop=population(growth)
        p,mass=pop.probabilities(x,mean,LIMITS)
        summary.append(dict(model=model,law=growth,scale_ng=mean,retained_probability=mass,
                            **summaries(x,p)))
        profiles.extend(dict(model=model,wet_mass_ng=v,probability=w) for v,w in zip(x,p,strict=True))
    write(folder/"prediction.csv",profiles)
    write(folder/"moments.csv",summary)
    write_json(folder/"settings.json",dict(
        source="https://doi.org/10.1038/s41467-024-46056-7, Fig 1c 8 Coulter histograms, "
               "suspended living HeLa. 9 to 24 µm sphere diameter gate. Axis as centers, "
               "weight each source bin by its recorded count or probability then normalize per repeat.",
        geometry="Assume a constant density of 1.06 ng/pL, matching the source. "
                 "Cross-study relative size from 340 dry mass anchors, empirical division ages. "
                 "Expansion follows the balanced protein growth law. Compare cycle variants.",
        primary="reference uses the current cell volume 2.425 pL, matched to no histogram. "
                "NoRI uses 250 pg and mean compartment density with assumed volume weights. "
                "Use mean_conditioned for the shape given the known 3.14 ng study average.",
        exposure="Published mean and SD across repeats known. Original y values unextracted. "
                 "Compare development columns B–G first. Keep H and I for a second transfer. "
                 "No independence of the reported aggregate and late replicates.",
        scores="Primary Wasserstein distance (ng), separately per replicate, then arithmetic mean. "
               "Also KS distance, signed errors in mean and CV, quantiles and tail mass. "
               "Retain all source bins, show mass beyond nominal gate. Normalize each repeat to unit mass.",
        axis_sha256=digest(AXIS),prediction_sha256=digest(folder/"prediction.csv")))


if __name__=="__main__":
    forecast()
