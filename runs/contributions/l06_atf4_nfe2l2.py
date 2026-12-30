"""R-HSA-9796068, acetylated NFE2L2 with MAFK binds the ATF4 gene.
l07_chd6 makes that dimer, acetylated by p300, and puts it on the NQO1
site; l07_mafg runs the MAFG branch on the same site. This adds the
second target gene of the pair, the one Reactome places in the
ER-stress arm, and follows it to a consequence this cell already has.

The free partner that becomes limiting is the acetyl-NFE2L2:MAFK dimer
of l07_chd6, which its shared allocation there now splits between the
NQO1 site, the MAFG branch and this element, so inducing ATF4 costs
NQO1 induction and the other way round. What sees the change
downstream: the ATF4 made here raises the supply of asparagine
synthetase (l10_asns), a canonical ATF4 target, so aspartate,
glutamine and ATP go into asparagine while NQO1 induction falls. The
NQO1 message itself is unaffected except through the shared dimer.

ATF4 is also made by translational control under the integrated stress
response, which this cell does not have, so this transcriptional route
is the only source here and understates the real one. Its other
targets, and the ATF4 that joins CHOP or the circadian repressors, are
left out, not set to zero. Nuclear entry of the new ATF4 is lumped into
translation, as other modules of this cell lump it.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l10_asns as asns, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_chd6 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Atf4Element(PromoterBinding):
    source = (
        "R-HSA-9796068 lists the acetylated NFE2L2 with MAFK on the "
        "ATF4 gene, with PMID 21087962 and PMID 26482881 as its "
        "references, as recalled and not re-read here: NFE2L2 binds an "
        "ARE in the ATF4 promoter and ATF4 expression follows NFE2L2 "
        "activity. No occupancy or rate is reported. Borrowed: the "
        "accessibility-gated 1/(U T) binding and 2 T residence that "
        "l07_chd6 uses for the NQO1 site, so the two elements differ "
        "only in how many there are. Assumed: one effective element."
    )


class Atf4Output(MNTTemplate):
    source = "Borrow the NQO1 Pol II weight per occupied site, with rapid processing and export."


class AsnsInduction(Component):
    source = (
        "ASNS is a long-established ATF4 target through its amino acid "
        "response element, as recalled and not re-read here. No "
        "induction ratio is used. Borrowed: the fractional induction "
        "law of NqoSupply in l07_chd6, up to a doubling of the "
        "existing supply. Assumed: a 0.01 U midpoint, tenfold the "
        "0.001 U that module uses for a message, because this acts on "
        "the translated factor rather than on the message itself. Both "
        "numbers are replaceable. The existing ASNS supply keeps its "
        "single owner and absorbs everything but this induction."
    )
    supply: Flow = reads_flow(U / T)
    factor: Stock = reads_amount(U)
    half = parameter(0.01 * U, within=(0.0001, 1000))
    induce = control(target=supply, replace=supply.baseline * (1 + factor / (half + factor)))


# Owned here: the ATF4 element, its occupied form, the message and the
# ATF4 protein. The dimer keeps its owner (l07_chd6) with the shared
# allocation there, and the ASNS enzyme keeps l10_asns with its supply.
site = cell.stock(nucleus, "atf4_are", U)
occupied = cell.stock(nucleus, "atf4_are_nfe2l2_mafk", U)
message, inactive, busy = (
    cell.stock(cytosol, "atf4_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
factor = cell.stock(cytosol, "atf4", U)
supply, = (p for p in asns.parts
           if isinstance(p, pt.Synthesis) and p.protein.key == asns.asns_assembly.chain.key)
parts: tuple[Component, ...] = (
    Atf4Element(free=pair, vacant=site, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l06_atf4_element_binding"),
    Atf4Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l06_atf4_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l06_atf4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=factor).named("l06_atf4_translation"),
    AsnsInduction(supply=supply.produce, factor=factor).named("l06_atf4_asns_induction"),
    pt.degradation(factor, 0.2 / T, source=(
        "Assume a 5 T lifetime for ATF4, short as reported for this "
        "factor, with no proteasome route resolved here."
    )),
)
# Offer 0.001 U receptive elements, as for the other elements of this cell.
start: dict[Stock, Quantity] = {
    site: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U, busy: 0 * U, factor: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=factor).named("bl_l06_atf4_nfe2l2_factor_access"),
)
