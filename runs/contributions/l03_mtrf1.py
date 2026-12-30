"""R-HSA-9937415 O75570 PMID 37141370. Select finite 55S pulses
already at the two noncanonical termination sites. These material
inputs are separate from complete products of rapid translation.
Use class I peptide release chemistry. Assume permissive GTP for
recruitment, without a hydrolysis charge to MTRF1. GFM2 carries
the recycling nucleotide. Omit specific identity of departing tRNAs.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_fastk as nd, l03_trmt61b as mt, l03_gfm2 as recycle
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class NativeTermination(Component):
    source = (
        "Assume 1 T encounters at unit input, permissive GTP half "
        "response at 1 U and 1 T hydrolysis. Combine MRRF recruitment "
        "and splitting for these traces. Return intact unmarked message "
        "and use the common GFM2-bound 39S reset."
    )
    enzyme: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    previous: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    mrrf: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recycling = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * enzyme * terminal * gtp / (1 * U + gtp),
                 per_cycle=[move(1, terminal, bound), spend(1, enzyme)])
    terminate = cycle(rate=release * bound,
                      per_cycle=[move(1, bound, post), form(1, enzyme), form(1, chain),
                                 form(1, previous)], publish_extent=True)
    split = cycle(rate=recycling * post * mrrf * loaded,
                  per_cycle=[spend(1, post), spend(1, mrrf), spend(1, loaded), form(1, held),
                             form(1, small), form(1, message), form(1, trna)], publish_extent=True)


active = cell.stock(matrix, "active_mtrf1", U)
# MTRF1 (UniProt O75570, GO:0016149) supplies the matrix pool read by NativeTermination.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "MTRF1", active, 0.1 * U / T,
    source='Assume unit mature matrix release factor.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("mtrf1_access"),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow MTRF1L free lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
for name, chain, message in (("co1", mt.protein, mt.co1), ("nd6", nd.nd6, nd.free)):
    inputs = {k: cell.stock(matrix, f"mt_{name}_{k}", U)
              for k in ("terminal", "bound", "post", "previous", "trna")}
    route = NativeTermination(enzyme=active, chain=chain, gtp=gtp, mrrf=recycle.mrrf,
                              loaded=recycle.loaded, held=recycle.held, small=mt.small,
                              message=message, **inputs)
    parts += (route.named(f"mtrf1_{name}"),)
    start.update({s: 0 * U for s in inputs.values()})
# At fixed CO1 terminal input vary ND6. Compare COX4I1 incorporation.
# Each released chain corresponds to one post particle or split event.
start.update(expression_birth.start)
