"""Q9UKX2, PMID 8145163. Adult limb type IIa context for MYH2
(doi:10.1007/s00401-012-1024-2). Use the two heavy chains of
skeletal myosin II and one regulatory light chain per head. Keep
l12_myl1 as sole owner of essential-chain loading and crossbridge
ATP use. Hepatocyte totals cannot scale assembled skeletal motors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_myl1 import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeIIaAssembly(Component):
    source = (
        "Assume folded chains dimerize before sequential MYLPF binding. "
        "Two equivalent vacant sites then one. Match MYL1 capture in "
        "1 T at 1 U. Commit both heads after second loading and count "
        "head equivalents thereafter, without physical dimer cleavage."
    )
    heavy: Stock = reads_amount(U)
    regulatory: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    half_loaded: Stock = reads_amount(U)
    heads: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    dimerize = cycle(rate=pairing * heavy * heavy / 2,
                     per_cycle=[spend(2, heavy), form(1, empty)])
    first = cycle(rate=2 * binding * empty * regulatory,
                  per_cycle=[move(1, empty, half_loaded), spend(1, regulatory)])
    second = cycle(rate=binding * half_loaded * regulatory,
                   per_cycle=[spend(1, half_loaded), spend(1, regulatory), form(2, heads)],
                   publish_extent=True)


heavy, regulatory, empty, partial = states = tuple(cell.stock(cytosol, name, U) for name in (
    "folded_myh2", "mobile_mylpf", "myh2_dimer", "myh2_dimer_one_mylpf",
))
parts: tuple[Component, ...] = (
    TypeIIaAssembly(heavy=heavy, regulatory=regulatory, empty=empty, half_loaded=partial, heads=precursor),
    Access(pool=heavy).named("myh2_chain_access"),
    Access(pool=regulatory).named("mobile_mylpf_access"),
    *(synthesis(s, 0 * U / T, source="Optional type IIa protein input.") for s in (heavy, regulatory)),
    *(degradation(s, 0.01 / T, source="Borrow l12_myl1 free precursor loss.") for s in (heavy, regulatory)),
)
# Replace direct precursor supply with free chains. Compare M-band ATP
# demand across MYH2 inputs. Count two heavy chains per intermediate
# dimer, one per downstream head including precursor losses.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
