"""DEPTOR modulates mTORC1-dependent relief of MAF1 repression.

OPM-Q8TB45-Q9H063. PMID 20516213, human cell and biochemical work,
identifies mTORC1 phosphorylation of MAF1 (S60, S68, S75) and weaker
Pol III repression. Select only idle MAF1 as substrate. Approximate
the functional change by halving its capture rate for both enzymes.
This is a modeling choice, not a measured binding affinity.

At fixed active mTORC1, compare DEPTOR pulses for free Pol III and
precursor completion. Count one MAF1 across free and bound forms and
three phosphates per modified MAF1. Keep the l04_maf1 closed cohort
on a window before phosphatase recovery. No Pol I effect inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l04_maf1 as maf
from runs.contributions.l06_bp1_priming import bp, deptor
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class MafRelief(Component):
    source = (
        "Use assembled mTORC1 as a proxy for rapidly exchanging nuclear "
        "activity. Borrow 4E-BP1 DEPTOR scale (eLife 68799 Fig 3c) "
        "of 65% maximal inhibition and assumed 1 U half effect. "
        "Assume 1/T per transfer at unit kinase and ATP, grouping "
        "three successive transfers by mean waiting time."
    )
    kinase: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inhibition = parameter(0.65, within=(0, 1))
    rate = parameter(1 / (3 * U * U * T), nonnegative=True)
    _active = kinase * (1 - inhibition * inhibitor / (1 * U + inhibitor))
    mark = cycle(rate=rate * _active * client * atp,
                 per_cycle=[move(1, client, modified), move(3, atp, adp)], publish_extent=True)


modified, g, gl = (cell.stock(nucleus, name, U) for name in (
    "nuclear_maf1_3p", "maf1_3p_pol3g", "maf1_3p_pol3gl",
))
parts: tuple[Component, ...] = (
    MafRelief(kinase=bp.mtor, inhibitor=deptor, client=maf.free, modified=modified,
              atp=bp.atp_c, adp=bp.adp_c),
    RemodelerAccess(pool=modified).named("maf1_3p_access"),
    *(maf.Maf1Binding(free=modified, enzyme=e, repressed=b,
                      association=0.5 / (U * T)).named(f"maf1_3p_{label}")
      for label, e, b in (("g", maf.g.pol3g, g), ("gl", maf.gl.free, gl))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (modified, g, gl)}
