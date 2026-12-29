"""Q96CX6. PMID 40963025 liver cysteine catabolism and PMID
42098103 cellular stability, reconstitution and structural studies.
Choose the CUL5 arm of the two supported scaffolds. Lower cysteine
stabilizes the adaptor. More assembled ligase can then reduce the
ferrous CDO1 cohort feeding sulfinate and CSAD. Count iron with
each client through retirement. Keep basal CDO1 renewal unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l05_cdo1 import active, cysteine
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_ube2f import active as core
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class AdaptorLoss(Component):
    source = (
        "Single effective first-order loss for free LRRC58. Assume "
        "0.05/T under scarcity and 0.15/T at saturation around the "
        "0.1/T ASB9 scale. Use CDO1's illustrative 3.1 U substrate "
        "scale as a reference only. Mechanism and midpoint unresolved. "
        "Cysteine is a signal here and is consumed by CDO1 separately."
    )
    receptor: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    basal = parameter(0.05 / T, nonnegative=True)
    extra = parameter(0.1 / T, nonnegative=True)
    half = parameter(3.1 * U, within=(0.001, 1000))
    decay = flow(source=receptor, target=retired,
                 rate=receptor * (basal + extra * thiol / (half + thiol)))


adaptor, module, ligase, retired, bound, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_lrrc58", "lrrc58_elob_eloc", "crl5_lrrc58", "retired_lrrc58",
        "lrrc58_cdo1", "tagged_cdo1", "proteasome_cdo1", "cdo1_peptide_equivalents",
    )
)
# Borrow ASB9 assembly and FEM1A 1/(U T) recognition and transfer.
# Assume one donor package per CDO1, inactive upon docking.
parts: tuple[Component, ...] = (
    synthesis(adaptor, 0 * U / T, source="Optional hepatic LRRC58 pulse."),
    AdaptorLoss(receptor=adaptor, thiol=cysteine, retired=retired).named("lrrc58_loss"),
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("lrrc58_elongins"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("lrrc58_cul5"),
    Recognition(free=ligase, client=active, complexed=bound, donor=donor, tagged=tagged).named("lrrc58_cdo1"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_cdo1"),
    Process(bound=busy, free=free, products=products).named("process_cdo1"),
    *(Access(pool=s).named("lrrc58_" + key + "_access") for s, key in (
        (adaptor, "free"), (module, "bc"), (ligase, "assembled"), (bound, "bound"), (active, "client"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
