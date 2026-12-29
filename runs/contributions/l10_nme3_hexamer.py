"""R-HSA-6806877. NME3 pulls NME1 into mixed hexamers that still charge NDPs.

The enzyme and the molecular form are the point of this event: not another
nucleoside diphosphate kinase reaction, which this cell already has in
l02_glycan for UDP, in l12_nme1 and l10_nme4_gdp for GDP and in the
l10_ndpk_* modules for deoxynucleotides, but the NME1:NME3 heterohexamer
as a form distinct from the NME1 pool. NME3 readily mixes with NME1, so
the subunits a mixed hexamer uses are subunits the free pool loses.

What distinguishes the changed form downstream is therefore not its
chemistry but where its capacity comes from. The mixed hexamer keeps the
same per-unit UDP charging coefficient as the free pool, so raising NME3
leaves UDP charging about where it was while the `active_ndpk` pool
shrinks, and everything that reads that pool slows with it: the
deoxynucleotide charging and return arms (l10_ndpk_dg, l10_ndpk_dt,
l10_ndpk_dc) and the NME1 fraction l12_nme1 recruits to coated pits for
local GTP. An NME3 cohort thus trades deoxynucleotide and pit capacity
for mixed-hexamer capacity at unchanged total chemistry. That is a
consequence of the model, not a measured preference: no isoform-specific
rate is claimed here.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_glycan import kinase, udp, utp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MixedHexamerAssembly(Component):
    source = (
        "Measured: UniProt Q13232 SUBUNIT, 'Homohexamer ... Heterohexamer "
        "with NME1', both from Erent et al. 2001 Eur J Biochem 268:1972 "
        "(PMID 11277919), the structural and catalytic characterization of "
        "human NDP kinase C (the DRnm23 product, NME3), which is also the "
        "reference Reactome gives for R-HSA-6806877. The event's catalyst "
        "is 'nucleoside diphosphate kinase activity of NME1:NME3 "
        "heterohexamer [cytosol]', so the mixed form, not NME3 alone, is "
        "the catalyst. "
        "Assumed: both rate constants, and the collapsed stoichiometry. A "
        "real mixed hexamer holds six subunits in an unstated NME1 to NME3 "
        "ratio, so one unit of NME3 here converts one unit of the free "
        "NME1-containing pool into one unit of mixed hexamer, carrying "
        "whatever one unit of that pool stood for in l02_glycan. Replace "
        "this with explicit subunit counts if a ratio is measured. Take "
        "0.5/(U T) joining and 0.1/T separation, an illustrative 5 U "
        "equilibrium ratio that keeps most supplied NME3 in mixed hexamers, "
        "the same placeholder pair used for the MGLL dimer in l10_mgll. "
        "'Readily' in the source is a direction, not a constant."
    )
    free: Stock = reads_amount(U)
    pool: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    joining = parameter(0.5 / (U * T), nonnegative=True)
    separation = parameter(0.1 / T, nonnegative=True)
    associate = cycle(
        rate=joining * free * pool,
        per_cycle=[spend(1, free), move(1, pool, mixed)], publish_extent=True,
    )
    separate = cycle(
        rate=separation * mixed,
        per_cycle=[move(1, mixed, pool), form(1, free)], publish_extent=True,
    )


class MixedHexamerRecharge(Component):
    source = (
        "Measured: Reactome R-HSA-6806877 gives the reaction as ATP plus "
        "NDP(3-) to ADP plus NTP in the cytosol, by the ping-pong "
        "phosphohistidine mechanism, for nucleoside diphosphates other than "
        "ADP. UniProt Q13232 lists 'UDP + ATP = UTP + ADP' among NME3's "
        "catalytic activities, so UDP is inside the event's NDP set and is "
        "the acceptor used here. "
        "Borrowed: the UDP acceptor, the reserved UTP cohort and the "
        "1/(U^2 T) coefficient from the free-pool UridineRecharge in "
        "l02_glycan, deliberately unchanged, so this arm substitutes for "
        "that one on identical chemistry and the only effect of NME3 is "
        "where the capacity sits. The shared cytosolic ATP and ADP come "
        "from l10_exchange and carry the same one-for-one debit. "
        "Assumed: that per-unit equality. Erent et al. measured catalytic "
        "properties of NDP kinase C, but no constant from them is "
        "transferred, so an isoform difference would be an invention; a "
        "measured kcat or Km ratio between the mixed hexamer and the NME1 "
        "homohexamer should replace this. Reactome places this form in the "
        "cytosol and that is where it is modeled, although UniProt Q13232 "
        "also locates NME3 at the mitochondrion outer membrane and the "
        "cilium basal body, which this cell does not represent. Implicit "
        "Mg, as elsewhere. The hexamer is retained."
    )
    mixed: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recharge = cycle(
        rate=activity * mixed * udp * atp,
        per_cycle=[spend(1, udp), spend(1, atp), form(1, utp), form(1, adp)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "free_nme3", U)
mixed = cell.stock(cytosol, "nme1_nme3_heterohexamer", U)
# Free NME3 is drawn on by joining and by its own loss, and the mixed hexamer
# by separation and by its own loss, so each gets one policy here, where both
# are declared. The pools this reads elsewhere already have one each: the
# NME1 pool in l12_nme1, UDP in l02_cant1 and cytosolic ATP in l10_exchange.
parts: tuple[Component, ...] = (
    MixedHexamerAssembly(free=free, pool=kinase, mixed=mixed).named("l10_nme3_mixed_assembly"),
    MixedHexamerRecharge(mixed=mixed, udp=udp, utp=utp, atp=atp_c,
                         adp=adp_c).named("l10_nme3_mixed_udp_recharge"),
    Access(pool=free).named("l10_free_nme3_access"),
    Access(pool=mixed).named("l10_nme1_nme3_access"),
    synthesis(free, 0 * U / T, source=(
        "Optional NME3 cohort only, starting empty, so the reference cell has "
        "no mixed hexamer and a run that supplies NME3 is the comparison. "
        "NME3 expression is not modeled in this cell and its abundance is "
        "unknown, which is distinct from zero: this is a switch, not a "
        "measurement. Replace with a Translation when NME3 mRNA is present."
    )),
    degradation(free, 0.05 / T, source=(
        "Assumed: 20 T mean lifetime for the free subunit, borrowed from the "
        "mobile NDPK cohort in l12_nme1 so the two forms retire alike."
    )),
    degradation(mixed, 0.05 / T, source=(
        "Assumed: the same 20 T lifetime for the mixed hexamer, so capacity is "
        "not trapped in it. One unit lost here retires the NME1 share with the "
        "NME3 share and does not return either to its free pool."
    )),
)
start: dict[Stock, Quantity] = {free: 0 * U, mixed: 0 * U}
