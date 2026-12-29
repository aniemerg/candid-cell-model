"""R-HSA-5082356. HSF1-dependent transactivation of DNAJB1, closing
a negative feedback onto HSF1 trimer reset.

Hata and Ohtsuka 1998 (PMID 9545528, human Hsp40 gene, promoter
reporters and gel shift) place the heat-responsive element in eight
contiguous nGAAn motifs upstream of the start site. A supershift
suggests HSF1 binding. The first-intron element may be dispensable.
Trinklein 2004 (PMID 15270074, K562 ChIP) found HSF1 on 15 of 17
heat-induced promoters of 32 assayed. Neither gives a rate here.

Treat the upstream element as one effective footprint holding one
trimer, so three HSF1 per occupied promoter. Occupancy feeds an
induced message, which raises the one existing nuclear dimer supply
in l02_dnajb1. More dimer speeds trimer capture with HSPA8, leaving
less free trimer for this site and for HSPA1A in l03_hsbp1. Kmiecik
2020 (PMID 32490574) has Hsc70 and DNAJB1 removing HSF1 from DNA
directly. Here a bound trimer first leaves at the borrowed off rate,
which understates that route.

Measured: none of the rates. Borrowed: promoter capture and
residence, Pol II weight, message decay, the dimer loss. Assumed:
locus weight, message midpoint, the induced ceiling. Total protein
in primary hepatocytes (PMID 35579278, EV2 Tab3 row 3904, median
3.03e5 copies per cell) does not give the nuclear dimer fraction or
the inducible part, so the illustrative 1 U basal dimer stays. Two
chains per dimer. Other listed outputs (HSBP1, HSPA1L, HSPB8) are
not assigned. Implemented and parsed only, not run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l02_dnajb1 as reset, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class HsfSite(PromoterBinding):
    source = (
        "PMID 9545528. Borrow open-dependent 1/(U T) capture and 2 T "
        "residence from E2F-scale occupancy for the active trimer."
    )


class Hsp40Output(MNTTemplate):
    source = (
        "Occupied element takes a residual Pol II completion share. "
        "Assume one processed transcript per completion and rapid export."
    )


class Hsp40Delivery(Component):
    source = (
        "Lump translation, dimerization and nuclear entry into the "
        "existing l02_dnajb1 supply. Assume a 0.001 U message midpoint "
        "and at most another 0.05 U dimer/T, equal to basal delivery, "
        "so up to 0.1 U new chains/T. Ribosome use is absorbed here."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.05 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant = cell.stock(nucleus, "dnajb1_hse", U)
occupied = cell.stock(nucleus, "dnajb1_hsf1_trimer", U)
message = cell.stock(cytosol, "dnajb1_induced_message", U)
inactive = cell.stock(cytosol, "dnajb1_inactive_message", U)
# The one owner of nuclear dimer supply stays in l02_dnajb1. No second synthesis.
supply, = (p for p in reset.parts if isinstance(p, pt.Synthesis) and p.protein.key == reset.helper.key)
parts: tuple[Component, ...] = (
    # reset.trimer already has its one share policy, in l02_dnajb4. Add none.
    HsfSite(free=reset.trimer, vacant=vacant, bound=occupied,
            opened=ac.opened, closed=ac.closed).named("l07b_dnajb1_hse_binding"),
    Hsp40Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("l07b_dnajb1_hsf1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_dnajb1_message_decay"),
    Hsp40Delivery(message=message, supply=supply.produce).named("l07b_dnajb1_induced_delivery"),
)
# The element is constitutive: 0.1% of the 1 U background locus weight,
# as for the AFP cohort. It is inert until a context supplies HSF1
# trimer, which starts at zero. Set it to zero to remove the feedback
# at equal HSF1 release and nuclear HSPA8.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U,
}
