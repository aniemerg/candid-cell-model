"""TH (P07101) phosphorylated at Ser19 is clamped by 14-3-3 gamma
(P61981) into a more active, longer-lived hydroxylase.

PMID 24947669 (Kleppe 2014, purified human proteins): TH-pS19 binds
14-3-3 gamma with Kd 3.2 nM, TH-pS40 does not, and the major complex
is one TH tetramer with one 14-3-3 dimer. Phosphatase speeds complex
dissociation 3 to 4 fold, and the dimer lowers PKA phosphorylation
of Ser40 3.5 fold. The paper takes binding to activate and stabilize
TH. PMID 7901013 (Sutherland 1993, in vitro): MAPKAP kinase 2
phosphorylates Ser19 and Ser40 of all four human isoforms, and
activation tracks Ser40, so Ser19 phosphate alone is not coded as
activating.

State and substrate. Active MK2 of l04_brf1_mk2 marks Ser19 on the
TH of l11_th with one ATP. A phosphatase lumped into a first-order
reset removes the mark. The marked form hydroxylates as before. The
14-3-3 gamma dimer of l05_mitf_ywha clamps two marked chains. The
clamped form is the state that matters: it hydroxylates tyrosine
faster, drawing tyrosine, BH4 and oxygen and making L-DOPA for DDC,
and it is outside both the reset and the loss of free TH. Compare
L-DOPA, BH4 use and total TH at matched TH and MK2 as gamma varies,
and gamma left for MITF and RalGAP.

Assumed: two marked chains per dimer through its two grooves, the
remaining chains of that tetramer untracked. A twofold activity
gain. A 10 T hold for the nM affinity, with no nM to U mapping.
Reset only after release. Ser40 is not a state here, so the
measured shielding of Ser40 is not represented. CaMKII, the other
Ser19 kinase, is not a cytosolic stock yet. The hepatocyte YWHAG
copy number in the packet (PMID 35579278, 4.6e5 per cell) is not
transferred to a catecholamine cell. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_brf1_mk2 import active as mk2
from runs.contributions.l05_mitf_ywha import gamma
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_th import TyrosineHydroxylation, bh4, carbinolamine, dopa, enzyme, l_tyr, oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ser19Clamp(Component):
    source = (
        "PMID 7901013 for the kinase, PMID 24947669 for the complex. "
        "Assumed scales: marking 1/(U2 T) with ATP and a 2 T reset as "
        "for Ser31 in l11_th_s31, clamp association 1/(U T) as for "
        "other 14-3-3 gamma clients, and a 10 T hold. One phosphate per "
        "marked chain, two marked chains per dimer. MK2 is retained."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * basal * atp,
                 per_cycle=[move(1, basal, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=removal * marked, per_cycle=[move(1, marked, basal), form(1, pi)])
    clamp = cycle(rate=association * marked * dimer,
                  per_cycle=[spend(2, marked), spend(1, dimer), form(1, held)],
                  publish_extent=True)
    unclamp = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(2, marked), form(1, dimer)])


marked, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "th_ps19", "th_ps19_pair_ywhag",
))
substrates = dict(tyr=l_tyr, reduced=bh4, gas=oxygen, product=dopa, spent=carbinolamine)
parts: tuple[Component, ...] = (
    Ser19Clamp(kinase=mk2, basal=enzyme, marked=marked, dimer=gamma, held=held, atp=atp_c,
               adp=adp_c, pi=phosphate_c).named("l02b_th_ser19_ywhag_clamp"),
    Access(pool=marked).named("l02b_th_ps19_access"),
    # Unclamped marked chains keep the l11_th kinetics.
    TyrosineHydroxylation(enzyme=marked, **substrates).named("l02b_th_ps19_hydroxylation"),
    # Two chains per clamped unit, each at an assumed twofold turnover.
    TyrosineHydroxylation(enzyme=held, turnover=4 / T,
                          **substrates).named("l02b_th_ps19_ywhag_hydroxylation"),
)
# Total TH chains: free + Ser31-marked + Ser19-marked + 2 * clamped.
# Each clamped unit holds one gamma dimer and two Ser19 phosphates.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
