"""P03891, RHEA:29091. IUCrD 2024 ih5004, mammalian PP-b module
contains ND2, ND4L, ND3 and ND6. Count ND2 and ND4L availability
together before the existing ND3 and ND6 accounting. This does not
assert a stable dimer or an order of module docking. Treat assembly
factors as sufficient. Only l10_complex_i performs electron transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_trmt61b as mt
from runs.contributions.l03_ndufv2 import rest
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ND2Provision(Component):
    source = (
        "Borrow unmodified MT-ND1 protein output per material unit "
        "with 1 U template and ribosome subunits. Assume rapid insertion "
        "and 1 T allocation at unit inputs. Orphan loss resides in l03_yme_nd."
    )
    template: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    nd2: Stock = reads_amount(U)
    nd4l: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    output = parameter(0.5 / (U * U * U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    translate = cycle(
        rate=output * small * large * template * precursor,
        per_cycle=[spend(1, precursor), form(1, nd2)], publish_extent=True,
    )
    allocate = cycle(
        rate=capture * nd2 * nd4l * partners,
        per_cycle=[spend(1, nd2), spend(1, nd4l), spend(1, partners), form(1, ready)],
        publish_extent=True,
    )


message = cell.stock(matrix, "poly_a_mt_nd2", U)
protein = cell.stock(matrix, "new_mt_nd2_subunit", U)
partners = cell.stock(matrix, "complementary_sets_before_ndufv1_v2_nd2_nd4l", U)
route = ND2Provision(template=message, small=mt.small, large=mt.mature_large,
                     precursor=mt.material, nd2=protein, nd4l=mt.protein3,
                     partners=partners, ready=rest)
# Vary ND2 transcript at fixed ND4L transcript and V2 supply. Each
# allocation consumes one of each chain. Excess ND2 translation can
# also deplete shared peptide material before ND4L becomes available.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {message: 0 * U, protein: 0 * U, partners: 0 * U}
