"""GSK3B marks FBXO4 on Ser12 so that it can dimerize and use cyclin D1.

Q9UKT5, PMID 18598945 (PMC2597358): GSK3B and not GSK3A phosphorylates
FBXO4 Ser12 with recombinant proteins. GSK3B knockdown, Ras-V12 or active
Akt lowers the mark and dimerization in human or mouse cells. S12A dimerizes
less, ubiquitinates cyclin D1 less and restores its turnover poorly. PMID
21242966: 14-3-3 epsilon docks on phosphorylated Ser12, and its knockdown
lowers dimerization and ligase activity.

l09_fbxo4 lumped dimerization into a competent receptor and l09_cryab
docked CRYAB on any FBXO4. Resolve the mark and the dimer in between. Only
dimerized FBXO4 goes on to CRYAB, SCF and exported pT286 cyclin D1. GSK3B
comes from the eligible cytosolic pool of l09_fbxo17, so Ser9 marking and
anchoring in l05_gskip and SCF-FBXO17 loss now also protect cyclin D1.

FBXO4 has no default supply. At a matched FBXO4 and cyclin pulse compare
GSK3B and 14-3-3 epsilon amounts. Count FBXO4 and one Ser12 phosphate in
every marked and dimer unit and through the ligase to its retirement.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_fbxo17 import client as gsk3b
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ywhae import dimer as ywhae
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class Ser12Dimerization(Component):
    source = (
        "PMIDs 18598945 and 21242966 for sites, partners and direction. No "
        "rate given. Borrow 1/(U2 T) at unit kinase and ATP from the GSK3B "
        "step on MITF and a 2 T mark lifetime from l05_gskip, with the "
        "phosphatase buffered. Assume marked FBXO4 pairs at 0.2/(U T) "
        "alone, fivefold lower than with 1 U 14-3-3 epsilon, and a 4 T "
        "dimer residence that shields the mark. Read 14-3-3 as a helper "
        "and leave it free, since its share in finished ligase is unknown. "
        "The weak dimerization of unmarked FBXO4 is left out."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    alone = parameter(0.2 / (U * T), nonnegative=True)
    helped = parameter(0.8 / (U * U * T), nonnegative=True)
    parting = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, plain), form(1, pi)])
    pair_up = cycle(rate=(alone + helped * helper) * marked * marked,
                    per_cycle=[move(2, marked, paired)], publish_extent=True)
    part = cycle(rate=0.5 * parting * paired, per_cycle=[move(2, paired, marked)])


# Paired counts FBXO4 chains held in dimers, two per dimer, so that one
# unit still matches one CRYAB chain and one receptor equivalent downstream.
fbxo4, marked, paired = (
    cell.stock(cytosol, name, U)
    for name in ("available_fbxo4_units", "fbxo4_ps12", "fbxo4_ps12_dimer_units")
)
parts: tuple[Component, ...] = (
    Ser12Dimerization(kinase=gsk3b, plain=fbxo4, marked=marked, paired=paired, helper=ywhae,
                      atp=atp_c, adp=adp_c, pi=phosphate_c).named("l09_fbxo4_ps12_dimerization"),
    Access(pool=marked).named("l09_fbxo4_ps12_access"),
    Access(pool=paired).named("l09_fbxo4_dimer_access"),
    synthesis(fbxo4, 0 * U / T, source="Optional FBXO4 precursor pulse. Assembled loss in l09_fbxo4."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fbxo4, marked, paired)}
