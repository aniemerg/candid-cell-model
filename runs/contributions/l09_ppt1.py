"""Follow lysosome-delivered cargo through a lipid-sensitive terminal step.

R03 P50897 row 293421 GO:0008474. Human lymphoblast observations
PMID 8816748 support accumulation of protein-derived lipid thioesters.
Allow initial fragmentation before PPT1. Only the final peptide clearance
step is gated here, a testable approximation rather than a universal
requirement for proteolysis.

Terminal digestion also frees lysine and arginine into the lumen (added
for GP-Q6ZP29-0015189). PQLC2 in l09_wdr41 is their exporter, reported for
cationic amino acids in PMID 23169667 (2012, abstract read) and for the
worm LAAT-1 in PMID 22822152 (abstract read), whose loss leaves both in
the lysosome. The cytosolic lysine then charges tRNA through KARS1, and
the lumenal arginine reaches the SLC38A9 steps in l10_slc38a9_raga and
l09_tm4sf5, so digested cargo signals to mTORC1 as well as feeding it
(PMID 29053970, abstract read). Supply PQLC2 with the cargo pulse. It is
zero by default, and without it both amino acids stay in the lumen. No
cargo is present at the start, so the default cell is unchanged. This
release is implemented, not executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_snat7 import lumen as lysosomal_glutamine
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_phagophore import delivered
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lat2 import leucine
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TerminalDigestion(Component):
    source = (
        "P50897 EC 3.1.2.22. For a controlled pulse, assume one palmitate "
        "per designated carrier equivalent. The two sorting rates sum to "
        "1/T. Use a synthetic 25 percent acylated fraction, replaceable "
        "by setting fraction to zero or one. Hydrolysis uses implicit water. "
        "Effective lysosomal peptidase activity pools terminal cleavage steps. "
        "Per leucine, free 0.6 lysine and 0.6 arginine, rounded from average "
        "protein composition near 9.7, 5.8 and 5.5 percent of residues, "
        "recalled and not re-read."
    )
    incoming: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    arginine: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    thioesterase: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    fraction = parameter(0.25, within=(0, 1))
    routing = parameter(1 / T, nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    digestion = parameter(1 / (U * T), nonnegative=True)
    acyl = flow(source=incoming, target=acylated, rate=routing * fraction * incoming)
    direct = flow(source=incoming, target=accessible, rate=routing * (1 - fraction) * incoming)
    hydrolyze = cycle(
        rate=removal * thioesterase * acylated,
        per_cycle=[spend(1, acylated), form(1, accessible), form(1, lipid)],
        publish_extent=True,
    )
    # Normalize one tracked leucine per digested cargo equivalent,
    # analogous to the single limiting leucine per l11_lat2 product.
    # Products remains the cumulative cargo counter, not free substrate.
    digest = cycle(rate=digestion * protease * accessible,
                   per_cycle=[spend(1, accessible), form(1, products), form(1, lumen),
                              form(0.6, lysine), form(0.6, arginine)])


class LeucineRecovery(Component):
    source = (
        "Q8NBW4 RHEA:73011. PMID 29053970, reconstituted transport "
        "Km ~90 micromolar for leucine. The 39 mM value concerns "
        "arginine transport, not activation. Assume permissive lumenal "
        "arginine and a forward gradient during cargo digestion. "
        "Use 1 U half-response since no lumen volume maps U to molarity. "
        "Assume unit carrier capacity of 1 U/T matching digestion. "
        "Lysosomal glutamine and arginine compete for the site at equal "
        "half-response; see l09_slc38a9_gln and l09_slc38a9_arg for their "
        "own export."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    rival: Stock = reads_amount(U)
    second_rival: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    export = flow(source=lumen, target=cytosolic,
                  rate=turnover * carrier * lumen / (half + lumen + rival + second_rival))


lumen = cell.stock(lysosome, "free_leucine", U)
# l09_wdr41 exports both of these and holds the arginine policy.
lysosomal_lysine = cell.stock(lysosome, "lysine", U)
lysosomal_arginine = cell.stock(lysosome, "free_arginine", U)
carrier = cell.stock(lysosome, "active_slc38a9", U)


ppt1 = cell.stock(lysosome, "active_ppt1", U)
precursor = cell.stock(lysosome, "ppt1_awaiting_lumen_delivery", U)
protease = cell.stock(lysosome, "terminal_lysosomal_peptidases", U)
acylated = cell.stock(lysosome, "palmitoylated_fragments", U)
accessible = cell.stock(lysosome, "accessible_fragments", U)
lipid = cell.stock(lysosome, "released_palmitate", U)
products = cell.stock(lysosome, "digested_cargo_equivalents", U)
terminal = TerminalDigestion(incoming=delivered, acylated=acylated, accessible=accessible,
                             lipid=lipid, lumen=lumen, lysine=lysosomal_lysine, arginine=lysosomal_arginine,
                             products=products, thioesterase=ppt1, protease=protease)
# Synthetic service times of 1 T at 1 U enzyme, faster than replacement.
parts: tuple[Component, ...] = (
    LeucineRecovery(carrier=carrier, lumen=lumen, rival=lysosomal_glutamine,
                    second_rival=lysosomal_arginine, cytosolic=leucine),
    synthesis(carrier, 0.1 * U / T, source="Assume mature carrier delivery matching protease supply."),
    degradation(carrier, 0.1 / T, source="Borrow 10 T lysosomal protease lifetime."),
    terminal, Access(pool=delivered).named("lysosome_arrival_access"),
    *(synthesis(s, 0.1 * U / T, source="Assume input of 0.1 U per T.") for s in (precursor, protease)),
    *(degradation(s, 0.1 / T, source="Assume a 10 T lifetime.") for s in (ppt1, protease)),
)
# Incoming + both fragment states + products tracks cumulative arrivals.
start: dict[Stock, Quantity] = {
    lumen: 0 * U, carrier: 1 * U, lysosomal_lysine: 0 * U, lysosomal_arginine: 0 * U,
    precursor: 0.1 * U, ppt1: 1 * U, protease: 1 * U, acylated: 0 * U, accessible: 0 * U,
    lipid: 0 * U, products: 0 * U,
}
