"""P03891, RHEA:29091. IUCrD 2024 ih5004, mammalian PP-b module
contains ND2, ND4L, ND3 and ND6. Count ND2 and ND4L availability
together before the existing ND3 and ND6 accounting. This does not
assert a stable dimer or an order of module docking. NDUFAF1 must
first join the ACAD9:ECSIT site in l03_ndufaf1. TMEM126B and TMEM186
are assumed sufficient.
 Only l10_complex_i performs electron transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_trmt61b as mt
from runs.contributions.l03_ndufv2 import rest
from runs.contributions.l03_ndufaf1 import core as scaffold
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ND2Provision(Component):
    source = (
        "Borrow unmodified MT-ND1 protein output per material unit "
        "with 1 U template and ribosome subunits. Assume rapid insertion "
        "and 1 T allocation at unit inputs. Orphan loss resides in l03_yme_nd."
    )
    cofactor: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    nd2: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    nd4l: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    output = parameter(0.5 / (U * U * U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    # Q9GZY4 doi:10.15252/embr.201948833 Fig 3E. Human cell
    # labeling showed 40% less ND2 synthesis upon MITRAC15 loss
    # with little turnover change. Borrow relative output only.
    # Assume rapid recruitment and 1 U midpoint, normalized at
    # 1 U available membrane factor. Keep YME1L1 loss unchanged.
    basal = parameter(0.6, within=(0, 1))
    _support = basal + (1 - basal) * 2 * cofactor / (1 * U + cofactor)
    translate = cycle(
        rate=output * _support * small * large * template * precursor,
        per_cycle=[spend(1, precursor), form(1, nd2)], publish_extent=True,
    )
    # doi:10.15252/embr.201948833 places ACAD9 after MITRAC15.
    # PMC8497999 supports ECSIT-bound ACAD9. Approximate one
    # available protomer site per ND2, shielded from orphan loss
    # until module commitment. Assume 1 T capture at unit scaffold.
    association = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=association * scaffold * nd2,
        per_cycle=[spend(1, scaffold), spend(1, nd2), form(1, protected)],
        publish_extent=True,
    )
    allocate = cycle(
        rate=capture * protected * nd4l * partners,
        per_cycle=[spend(1, protected), form(1, scaffold), spend(1, nd4l), spend(1, partners), form(1, ready)],
        publish_extent=True,
    )


message = cell.stock(matrix, "poly_a_mt_nd2", U)
protein = cell.stock(matrix, "new_mt_nd2_subunit", U)
partners = cell.stock(matrix, "complementary_sets_before_ndufv1_v2_nd2_nd4l", U)
cofactor = cell.stock(matrix, "available_mitrac15", U)
# At matched ACAD9 vary ECSIT and compare oleate use, free ND2
# capture by YME1L1 and module output. Each protected ND2 retains
# one deflavinated ACAD9 site until release back to the bound pool.
protected = cell.stock(matrix, "acad9_ecsit_nd2", U)
route = ND2Provision(scaffold=scaffold, protected=protected,
                     cofactor=cofactor, template=message, small=mt.small, large=mt.mature_large,
                     precursor=mt.material, nd2=protein, nd4l=mt.protein3,
                     partners=partners, ready=rest)
# Vary ND2 transcript at fixed ND4L transcript and V2 supply. Each
# allocation consumes one of each chain. Excess ND2 translation can
# also deplete shared peptide material before ND4L becomes available.
parts: tuple[Component, ...] = (
    route,
    synthesis(cofactor, 0.05 * U / T, source="Assume balanced membrane delivery at unit factor."),
    degradation(cofactor, 0.05 / T, source="Borrow COX18 lifetime. Total hepatocyte copies do not fix free fraction."),
)
start: dict[Stock, Quantity] = {protected: 0 * U, cofactor: 1 * U, message: 0 * U, protein: 0 * U, partners: 0 * U}
