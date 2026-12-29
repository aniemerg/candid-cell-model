"""O14773. PMID 8215436 purified human tripeptidyl peptidase,
acid optimum near pH 5. Select an accessible nine-residue TAPL
pulse with one tracked N-terminal leucine. Compete with PLBD1.
Each TPP1 cut releases three residues as an intact peptide. Only
the first tripeptide carries the tracer. Compare SLC38A9 export
after terminal hydrolysis versus direct PLBD1 cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import acid, lysosome
from runs.contributions.l09_abcb9 import imported
from runs.contributions.l09_ppt1 import lumen, protease
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis
from runs.nuclear_inventory import cell


class TripletRemoval(Component):
    source = (
        "Use equal 1 U occupancy scales for both lengths competing "
        "for one active site and borrow 1/T terminal digestion scale. "
        "Assume acid permission at 1 U midpoint, without conversion "
        "to pH. Lump final release of leucine and remaining two "
        "residues by terminal peptidases. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    _effective = turnover * enzyme * acid / (1 * U + acid) / (1 * U + nine + six)
    initial = cycle(rate=_effective * nine, per_cycle=[move(1, nine, six), form(1, first)])
    final = cycle(rate=_effective * six, per_cycle=[spend(1, six), form(2, other)])
    recover = cycle(rate=cleavage * terminal * first,
                    per_cycle=[move(1, first, leucine), form(2, rest)], publish_extent=True)


enzyme, six, first, other, rest = (
    cell.stock(lysosome, name, U) for name in (
        "mature_tpp1", "tpp1_hexapeptide", "tpp1_leucine_tripeptide",
        "tpp1_remaining_tripeptides", "tpp1_nontracer_residues",
    )
)
parts: tuple[Component, ...] = (
    TripletRemoval(enzyme=enzyme, acid=acid, nine=imported, six=six, first=first,
                   other=other, terminal=protease, leucine=lumen, rest=rest),
    Access(pool=imported).named("tapl_peptide_access"),
    synthesis(enzyme, 0.1 * U / T, source="Borrow PLBD1 mature lysosomal supply."),
    degradation(enzyme, 0.1 / T, source="Assume same 10 T lifetime as PLBD1."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, **{s: 0 * U for s in (six, first, other, rest)}}
