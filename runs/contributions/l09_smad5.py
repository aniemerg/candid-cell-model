"""OPM-Q04771-Q99717. PMID 9748228 links BMP7 to endogenous
Smad5 phosphorylation and Smad4 association in P19 cells. Transfer
that route to the optional human BMP9-responsive ALK2 pool based
on grouped SMAD1/5/8 readouts (PMID 35177083). Assign no exclusive
type I receptor preference. Compare SMAD1-CBP occupancy at matched
SMAD4 supply. Count two SMAD5, four phosphates and one SMAD4 in
each nuclear complex. Keep the SMAD5 cohort closed like SMAD1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_acvr2a import activated, atp_c, adp_c
from runs.contributions.l07_smad import smad4
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SMAD5Response(Component):
    source = (
        "Borrow ALK2 dual C-terminal mark rate from SMAD1 at 0.5/T "
        "for unit ATP and receptor. Lump trimer assembly with entry "
        "and dissociation with return. Borrow SMAD1 2:1 ratio, unit "
        "encounter scale and 2 T residence. Retain marks over pulse."
    )
    receptor: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    writing = parameter(0.5 / (U * U * T), nonnegative=True)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=writing * receptor * resting * atp,
                 per_cycle=[move(1, resting, marked), move(2, atp, adp)])
    enter = cycle(rate=pairing * marked * marked * partner,
                  per_cycle=[spend(2, marked), move(1, partner, trimer)], publish_extent=True)
    leave = cycle(rate=release * trimer,
                  per_cycle=[form(2, marked), move(1, trimer, partner)])


resting = cell.stock(cytosol, "available_smad5", U)
marked = cell.stock(cytosol, "dual_phospho_smad5", U)
trimer = cell.stock(nucleus, "smad5_smad4_trimer", U)
parts: tuple[Component, ...] = (
    SMAD5Response(receptor=activated, resting=resting, marked=marked,
                  partner=smad4, trimer=trimer, atp=atp_c, adp=adp_c),
    # Marked SMAD5 is also held at the envelope in l05_tmem53. One policy, owned here.
    Access(pool=marked).named("l09_phospho_smad5_access"),
)
start: dict[Stock, Quantity] = {resting: 0 * U, marked: 0 * U, trimer: 0 * U}
