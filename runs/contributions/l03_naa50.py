"""An in vitro H4 observation as an optional pre-deposition hypothesis.

R03 Q9GZZ1 rows 673421 and 673442 (IDA). PMID 19744929 reports
recombinant human NAA50 acetylating H4 in vitro. UniProt Q9GZZ1
notes uncertainty in vivo. Count one unspecified acceptor per supplied
soluble H4 equivalent, assuming access before nuclear import. No site
specificity or deposition into the existing nucleosome cohort is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleH4Acetylation(Component):
    source = (
        "GO:0010485. One acetyl group transferred with protons buffered. "
        "Use illustrative 0.3/T fractional transfer at 1 U donor and enzyme, "
        "matching the nominal l07_h4 scale without using its nuclear donor."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # NAA50 Q9GZZ1, human apparent Km 5 uM for Acetyl-CoA, PMID 22311970.
    # Assume 100 micromolar per U for acetyl_coa. Retain the original low-substrate slope.
    apparent_naa50_donor = parameter(0.05 * U, within=(1e-8, 100000))
    transfer = cycle(
        rate=(activity * enzyme * acceptor * donor)
                 * apparent_naa50_donor / (apparent_naa50_donor + donor),
        per_cycle=[spend(1, acceptor), spend(1, donor), form(1, modified), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_naa50", U)
acceptor = cell.stock(cytosol, "soluble_h4_unmodified", U)
modified = cell.stock(cytosol, "soluble_h4_acetylated", U)
reaction = SolubleH4Acetylation(enzyme=active, acceptor=acceptor, modified=modified,
                               donor=donor, released=coa)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced maturation at 1 U.")
loss = degradation(active, 0.05 / T, source="Illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# No experimental substrate by default. A 1 U pulse competes with NatA
# for acetyl-CoA. The transfer extent counts both H4 modified and CoA freed.
start: dict[Stock, Quantity] = {active: 1 * U, acceptor: 0 * U, modified: 0 * U}
