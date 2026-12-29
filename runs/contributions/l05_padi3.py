"""Q9ULW8 RHEA:18089. PMID 27866708 links human PADI3,
TCHH and TGM3 in hair. PMID 9346937 motivates deimination before
TGM3 crosslinking. Track one remaining arginine per otherwise
permissive TCHH chain in a follicular pulse. Assume its hydrolysis
exposes the chain. Resolve one intermolecular Gln-Lys link between
two such chains. Ignore further assembly. Buffer water and protons.

At matched processed TGM3 and calcium, vary PADI3 and compare free
calcium-bound TGM3. Each linked pair accounts for two deiminations
and one transamidation, releasing three ammonium in total. Include
one TCHH and one calcium-loaded TGM3 in each captured intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_sprr2d import active, calcium, ammonium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Trichohyalin(Component):
    source = (
        "Assume rapid nondepleting calcium activation with unit midpoint. "
        "Borrow loricrin encounter and escape scales and 1/T per transfer "
        "at unit substrate. Approximate two-chain encounter sequentially."
    )
    pad: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    tg: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nh4: Stock = reads_amount(U)
    edit = parameter(1 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    expose = cycle(rate=edit * pad * precursor * ca / (1 * U + ca),
                   per_cycle=[move(1, precursor, soluble), form(1, nh4)], publish_extent=True)
    dock = cycle(rate=bind * tg * soluble, per_cycle=[move(1, tg, held), spend(1, soluble)])
    escape = cycle(rate=off * held, per_cycle=[move(1, held, tg), form(1, soluble)])
    link = cycle(rate=transfer * held * soluble,
                 per_cycle=[move(1, held, tg), move(1, soluble, product), form(1, nh4)], publish_extent=True)


pad, precursor, soluble, held, linked = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "competent_padi3", "tchh_granular", "deiminated_tchh", "ca_tgm3_tchh", "linked_tchh_pair",
    )
)
parts: tuple[Component, ...] = (
    Trichohyalin(pad=pad, ca=calcium, precursor=precursor, soluble=soluble, tg=active,
                 held=held, product=linked, nh4=ammonium),
    Access(pool=held).named("tgm3_tchh_access"),
    Access(pool=soluble).named("deiminated_tchh_access"),
    synthesis(pad, 0 * U / T, source="Optional follicular PADI3 arrival."),
    degradation(pad, 0.1 / T, source="Borrow free TGM3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
