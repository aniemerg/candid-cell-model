"""MAR08371. At matched MPI supply, compare PMM2 priming and
pyruvate kinase delivery as KDN synthesis takes Man6P and PEP.
C6 + C3 yields C9 and one of two phosphates is released.
Keep KDN9P distinct from Neu5Ac9P pending human phosphatase specificity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_nans import nans
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_pyruvate import pep
from runs.contributions.l12_mpi import six
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KdnCondensation(Component):
    source = (
        "Q9NR45 PMID 10749855 human NANS has much lower activity with "
        "Man6P than ManNAc6P. Assume 5% of the l01_nans dilute coefficient, "
        "ignoring site saturation. Water buffered. Keep established active "
        "units since PMID 35579278 total hepatocyte copies (164000) lack "
        "active fraction and copies/U."
    )
    enzyme: Stock = reads_amount(U)
    hexose: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    efficiency = parameter(0.05 / (U * U * T), nonnegative=True)
    extend = cycle(rate=efficiency * enzyme * donor * hexose,
                   per_cycle=[spend(1, hexose), spend(1, donor), form(1, acid), form(1, phosphate)],
                   publish_extent=True)


kdn9p = cell.stock(cytosol, "kdn_9_phosphate", U)
route = KdnCondensation(enzyme=nans, hexose=six, donor=pep, acid=kdn9p, phosphate=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {kdn9p: 0 * U}
