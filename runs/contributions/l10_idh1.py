"""O75874 MAR00710. Cytosolic IDH1 competes with or supplies ACLY.

PMID 10521434 recombinant human PICD, apparent Km 76 µM isocitrate
and 112 µM NADP+. Use this matched pair with l10_acly 100 µM/U.
Restrict to Mg-replete cytosolic IDH1. Compare an NADP+ and isocitrate
pulse with AKG, CO2 and NADPH input. Preserve C6 through aconitase,
C5 plus CO2 across IDH1 and the sum of both NADP redox states.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_glut1 import downhill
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
        "PMC3340216 human wild-type IDH1 supports reductive carboxylation. "
        "Do not transfer acidic assay kinetics. Assume 1 U reverse scales "
        "for AKG, NADPH and dissolved CO2 with a 0.1 reverse weight "
        "favoring oxidation at equal amounts. This sets an illustrative "
        "zero-flux quotient, not a measured equilibrium. Use one shared "
        "1/T dimer turnover as for ME1. PMID 35579278 hepatocyte total "
        "copies lack compartment fraction and copies per U."
    )
    dimer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    weight = parameter(0.1, nonnegative=True)
    _i = substrate / (0.76 * U)
    _n = oxidized / (1.12 * U)
    _a = product / (1 * U)
    _r = reduced / (1 * U)
    _c = carbon / (1 * U)
    _forward = _i * _n
    _reverse = weight * _a * _r * _c
    _scale = turnover * dimer / (
        (1 + _i) * (1 + _n) + weight * ((1 + _a) * (1 + _r) * (1 + _c) - 1)
    )
    oxidize = cycle(
        rate=_scale * downhill.of(_forward, _reverse),
        per_cycle=[move(1, substrate, product), move(1, oxidized, reduced), form(1, carbon)],
        publish_extent=True,
    )
    carboxylate = cycle(
        rate=_scale * downhill.of(_reverse, _forward),
        per_cycle=[move(1, product, substrate), move(1, reduced, oxidized), spend(1, carbon)],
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
