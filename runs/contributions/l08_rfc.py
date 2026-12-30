"""MAR00050 SLC19A1. Resolve the anion antiport in the title
with thiamine diphosphate rather than water as counter-substrate.
PMID 35952336 supports human RFC-dependent TPP efflux in HEK293.
PMC3770294 reports 3–7 µM for reduced folate entry. Choose 5 µM
at 1 µM/U. Assume one-for-one exchange in a neutral-pH bath,
with a buffered charge difference and no SLC44A4 in this case.
Only exchangeable 5-formyl-THF monoglutamate is represented.

MAR00053. doi:10.1038/s41421-022-00508-w resolves human
SLC19A1 with 5-methyl-THF. Use the same 5 µM proxy within
the reported range. Compare GNMT sequestration as competing
5-formyl-THF varies. Assume the accessible methyl pool is also
monoglutamate and include both folate transfers in TPP return.

MAR01047. Select oxidized folic acid for the generic folate.
PMC3770294 reports very low RFC affinity relative to reduced forms.
Use a 200 µM illustrative scale, 40-fold higher midpoint. Compare
DHFR delivery at fixed TPP with methyl-THF input varied. Each net
folic acid entry supplies a distinct oxidized folate, requiring
reduction before joining DHF and THF.

MAR01780. GGH supplies extracellular THF monoglutamate.
Borrow the reduced folate 5 µM midpoint for unsubstituted THF.
At equal extracellular diglutamate compare SHMT1 availability
and FPGS trapping with varying GGH. Count each THF core once,
including the diglutamate and chain-extended intracellular pool.
Each entry releases a TPP as for methyl-THF.

MAR01782. PMID 11997266 demonstrates mammalian RFC-mediated
thiamine monophosphate (TMP) uptake in murine cells. Select TPP
as counterion with the same 1 U occupancy scale, as an illustrative
pair. No free thiamine or untracked phosphorylation. Compare the
mitochondrial SLC25A19 reverse flux and GNMT input as TMP competes.
Count each net TMP entering against one TPP exiting.

At fixed available TPP compare MTHFS flux and PDC cofactor
delivery as external 5-formyl-THF rises. Track each net folate
entering against one TPP released. No water stock is debited.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_mthfr import methyl
from runs.contributions.l05_shmt1 import thf
from runs.contributions.l09_ggh import core
from runs.contributions.l06_mthfs import stored
from runs.contributions.l06_tpk1 import tmp_c, tpp_c
from runs.contributions.l08_slc44a4 import lumen
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_folic_acid import folate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReducedFolateExchange(Component):
    source = (
        "Assume equal effective volumes, equal face affinities, "
        "1 U TPP midpoint and 1/T maximum as for SLC44A4. "
        "No obligatory interaction with intracellular kinases."
    )
    carrier: Stock = reads_amount(U)
    ui: Stock = reads_amount(U)
    uo: Stock = reads_amount(U)
    fi: Stock = reads_amount(U)
    fo: Stock = reads_amount(U)
    mi: Stock = reads_amount(U)
    mo: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    acid_half = parameter(200 * U, within=(0.001, 1000))
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    folate_half = parameter(5 * U, within=(0.001, 1000))
    tpp_half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * carrier / (1 + ai / acid_half + (fi + mi + ui) / folate_half + (ti + pi) / tpp_half) / (
        1 + ao / acid_half + (fo + mo + uo) / folate_half + (to + po) / tpp_half
    )
    tmp_entry = cycle(rate=_capacity * po / tpp_half * ti / tpp_half,
                      per_cycle=[move(1, po, pi), move(1, ti, to)], publish_extent=True)
    tmp_exit = cycle(rate=_capacity * pi / tpp_half * to / tpp_half,
                     per_cycle=[move(1, pi, po), move(1, to, ti)], publish_extent=True)
    thf_entry = cycle(rate=_capacity * uo / folate_half * ti / tpp_half,
                      per_cycle=[move(1, uo, ui), move(1, ti, to)], publish_extent=True)
    thf_exit = cycle(rate=_capacity * ui / folate_half * to / tpp_half,
                     per_cycle=[move(1, ui, uo), move(1, to, ti)], publish_extent=True)
    methyl_entry = cycle(rate=_capacity * mo / folate_half * ti / tpp_half,
                         per_cycle=[move(1, mo, mi), move(1, ti, to)], publish_extent=True)
    methyl_exit = cycle(rate=_capacity * mi / folate_half * to / tpp_half,
                        per_cycle=[move(1, mi, mo), move(1, to, ti)], publish_extent=True)
    acid_entry = cycle(rate=_capacity * ao / acid_half * ti / tpp_half,
                       per_cycle=[move(1, ao, ai), move(1, ti, to)], publish_extent=True)
    acid_exit = cycle(rate=_capacity * ai / acid_half * to / tpp_half,
                      per_cycle=[move(1, ai, ao), move(1, to, ti)], publish_extent=True)
    entry = cycle(rate=_capacity * fo / folate_half * ti / tpp_half,
                  per_cycle=[move(1, fo, fi), move(1, ti, to)], publish_extent=True)
    exit_cell = cycle(rate=_capacity * fi / folate_half * to / tpp_half,
                      per_cycle=[move(1, fi, fo), move(1, to, ti)], publish_extent=True)


active = cell.stock(cytosol, "surface_slc19a1", U)
methyl_out = cell.stock(cytosol, "outside_5_methyl_thf", U)
acid_out = cell.stock(cytosol, "outside_folic_acid", U)
tmp_out = cell.stock(cytosol, "outside_thiamine_monophosphate", U)
outside = cell.stock(cytosol, "outside_5_formyl_thf", U)
parts: tuple[Component, ...] = (
    ReducedFolateExchange(carrier=active, fi=stored, fo=outside, ti=tpp_c, to=lumen,
                          ui=thf, uo=core, mi=methyl, mo=methyl_out, ai=folate, ao=acid_out,
                          pi=tmp_c, po=tmp_out),
    Access(pool=tmp_c).named("cytosolic_thiamine_monophosphate_access"),
    Access(pool=folate).named("cytosolic_folic_acid_access"),
    Access(pool=lumen).named("external_thiamine_diphosphate_access"),
    synthesis(active, 0 * U / T, source="Optional surface RFC cohort."),
    degradation(active, 0.05 / T, source="Borrow SLC44A4 20 T residence."),
)
start: dict[Stock, Quantity] = {
    p: 0 * U for p in (active, outside, methyl_out, acid_out, tmp_out)
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=tmp_out).named("bl_l08_rfc_tmp_out_access"),
)
