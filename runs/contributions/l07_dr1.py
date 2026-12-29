"""Q01658. PMID 8670811 and PMC2241854 support TBP association
by DR1-DRAP1 (NC2) and context-dependent opposition to TFIIB.
Select a sensitive promoter cohort in the existing incomplete
PIC inventory. Assume DNA-bound TBP before TFIIB and no competing
TFIIA while NC2 is retained. No universal NC2 repression inferred.

Compare equal DR1 message with different PRRC2C and fixed DRAP1,
reassigning a fraction of competent scaffolds to l07_tfiib.partial.
Follow TFIIB incorporation, Mediator docking and ACTB output alongside
the separate ribosome demand of DR1 translation. Use only completed
main products. Count one DR1 and one DRAP1 per pair or blocked site.
A blocked site also holds one scaffold until release. Recycle free
DR1 for cytosolic loss and conserve DRAP1 over the short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_prrc2c import product
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tfiib import partial
from runs.nuclear_inventory import cell, nucleus


class DrTransit(Component):
    source = "Borrow 1 T nuclear arrival and 2 T free residence from BMAL1. Buffer carriers."
    soluble: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=soluble, target=local, rate=entry * soluble, publish_total=True)
    leave = flow(source=local, target=soluble, rate=exit_rate * local)


class NcContact(NucleosomeContact):
    source = "Assume 1/(U T) association and 2 T residence for dimer and TBP contact."


dr1, drap1, nc2, blocked = (
    cell.stock(nucleus, key, U) for key in ("nuclear_dr1", "free_drap1", "dr1_drap1", "nc2_tbp_partial_pic")
)
parts: tuple[Component, ...] = (
    DrTransit(soluble=product, local=dr1),
    NcContact(reader=dr1, free=drap1, bound=nc2).named("nc2_pair"),
    NcContact(reader=nc2, free=partial, bound=blocked).named("nc2_tbp_hold"),
    *(RemodelerAccess(pool=s).named("dr1_access_" + key)
      for key, s in (("soluble", product), ("nuclear", dr1), ("pair", nc2))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dr1, drap1, nc2, blocked)}
