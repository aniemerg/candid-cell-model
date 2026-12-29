"""O75874 RHEA:19629. Cytosolic oxidative branch competing with ACLY.

PMID 10521434 recombinant human PICD, apparent Km 76 µM isocitrate
and 112 µM NADP+. Use this matched pair with l10_acly 100 µM/U.
Restrict to cytosolic IDH1 and Mg-replete oxidative pulses. Omit the
peroxisomal fraction and reductive carboxylation. Preserve C6 through
aconitase and release one CO2 per C5 reaching the BBOX1 substrate pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import gas, keto
from runs.contributions.l03_slc25a1 import citrate_c
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_fdxr import MatrixAconitase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicAconitase(MatrixAconitase):
    source = (
        "Human ACO1 P21399. Count only Fe-S-loaded enzyme, excluding "
        "RNA-binding apo IRP1. Borrow ACO2 6:91 equilibrium, 1/(U T) "
        "reverse rate and 3/T isocitrate access shared with IDH1."
    )


class CytosolicIsocitrateOxidation(Component):
    source = (
        "Assume independent saturation and 1/T dimer turnover as for "
        "ME1. Protein mass per U is unknown, so omit specific activity."
    )
    dimer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * dimer * substrate / (0.76 * U + substrate)
        * oxidized / (1.12 * U + oxidized),
        per_cycle=[move(1, substrate, product), move(1, oxidized, reduced), form(1, carbon)],
        publish_extent=True,
    )


aco1 = cell.stock(cytosol, "holo_aco1", U)
idh1 = cell.stock(cytosol, "active_idh1_dimer", U)
isocitrate = cell.stock(cytosol, "isocitrate", U)
isomerize = CytosolicAconitase(active=aco1, citrate=citrate_c, isocitrate=isocitrate)
reaction = CytosolicIsocitrateOxidation(
    dimer=idh1, substrate=isocitrate, oxidized=nadp, reduced=nadph, product=keto, carbon=gas,
)
parts: tuple[Component, ...] = (
    isomerize, reaction,
    *(p for e in (aco1, idh1) for p in (
        synthesis(e, 0.1 * U / T, source="Assume balanced active supply at 1 U as for ACLY."),
        degradation(e, 0.1 / T, source="Borrow ACLY mean lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {aco1: 1 * U, idh1: 1 * U, isocitrate: 0 * U}
