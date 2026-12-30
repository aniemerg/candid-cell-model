"""Load thiamine diphosphate onto cofactor-deficient PDC sites.

Move 0.5 U of l03_pdk4.pdc to apo and supply 1 U cytosolic thiamine.
Compare different free UTP pulses and track oxidation.convert and PDK4
phosphorylation. An occupied site retains its cofactor even when
phosphorylated. Cytosolic UTP reserved in l02_glycan is excluded.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import ump
from runs.contributions.l03_pdk4 import pdc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.nucleotide_pools import utp
from runs.protein_turnover import degradation, synthesis


class ThiamineActivation(Component):
    source = (
        "Q9H3S4 row 682877 (IDA), PMID 38547260 human cell evidence "
        "links UTP use by TPK1 to pyruvate oxidation. Omit alternative "
        "donors seen in vitro. Assume buffered magnesium. IUPHAR/BPS "
        "SLC25A19 stoichiometry, one thiamine diphosphate imported for "
        "one monophosphate exported. Model forward exchange in a short "
        "pulse, with carrier assigned to the matrix side. Count PDC "
        "equivalents by active-site capacity. Assume low occupancy, "
        "1/T fractional turnover at unit partners, and rapid availability "
        "of other cofactors once loaded."
    )
    kinase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    thiamine: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    tpp_c: Stock = reads_amount(U)
    tpp_m: Stock = reads_amount(U)
    tmp_m: Stock = reads_amount(U)
    tmp_c: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(
        rate=transfer * kinase * thiamine * utp,
        per_cycle=[spend(1, thiamine), spend(1, utp), form(1, tpp_c), form(1, ump)],
        publish_extent=True,
    )
    import_tpp = cycle(
        rate=exchange * carrier * tpp_c * tmp_m,
        per_cycle=[spend(1, tpp_c), spend(1, tmp_m), form(1, tpp_m), form(1, tmp_c)],
        publish_extent=True,
    )
    load = cycle(
        rate=association * tpp_m * apo,
        per_cycle=[spend(1, tpp_m), spend(1, apo), form(1, holo)],
        publish_extent=True,
    )


tpk1 = cell.stock(cytosol, "active_tpk1", U)
carrier = cell.stock(matrix, "active_slc25a19", U)
thiamine = cell.stock(cytosol, "thiamine", U)
tpp_c = cell.stock(cytosol, "thiamine_diphosphate", U)
tpp_m = cell.stock(matrix, "thiamine_diphosphate", U)
tmp_c = cell.stock(cytosol, "thiamine_monophosphate", U)
tmp_m = cell.stock(matrix, "thiamine_monophosphate", U)
apo = cell.stock(matrix, "apo_pdc", U)
delivery = ThiamineActivation(
    kinase=tpk1, carrier=carrier, thiamine=thiamine, utp=utp, ump=ump,
    tpp_c=tpp_c, tpp_m=tpp_m, tmp_c=tmp_c, tmp_m=tmp_m, apo=apo, holo=pdc,
)
parts: tuple[Component, ...] = (
    delivery,
    # Thiamine activation here and the Miro C-terminal hydrolysis of
    # l03_rhot2 both draw on free cytosolic UTP.
    Access(pool=utp).named("cytosolic_free_utp_access"),
    *(synthesis(e, 0.05 * U / T, source="Assume steady delivery at 1 U active protein.")
      for e in (tpk1, carrier)),
    *(degradation(e, 0.05 / T, source="Borrow synthetic PDK4 loss rate.")
      for e in (tpk1, carrier)),
)
# Synthetic counter-substrate reserve. No new pulse or apo sites at baseline.
start: dict[Stock, Quantity] = {
    tpk1: 1 * U, carrier: 1 * U, thiamine: 0 * U, utp: 0 * U, tpp_c: 0 * U,
    tpp_m: 0 * U, tmp_c: 0 * U, tmp_m: 1 * U, apo: 0 * U,
}
