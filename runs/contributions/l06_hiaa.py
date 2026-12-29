"""At equal MAOA input compare ADH1C alcohol formation and matrix
ALDH2 delivery with variable cytosolic aldehyde load. Each oxidation
adds one local NADH and retains one indole in the corresponding
compartment. Water and H+ buffered.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, reads_amount
from runs.contributions.l10_aldh9a1 import active, reaction, apal, tmabal, nad, nadh
from runs.contributions.l10_maoa import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytosolicIndoleAcid(Component):
    source = (
        "MAR04559 RHEA:31216. PMID 2436624 isolated human erythrocytes "
        "support extra-mitochondrial acid formation. Select P49189 as "
        "Human-GEM candidate only, isoform unresolved. Borrow l10_aldh9a1 "
        "0.5 U midpoint and minor substrate coefficient 0.2/(U T), using "
        "residual capacity after TMABAL and APAL in low NAD+ regime."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    betaine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    _available = enzyme * reaction.half / (reaction.half + amine + betaine)
    oxidize = cycle(rate=reaction.activity * reaction.relative * _available * donor
                    * substrate / (reaction.half + substrate),
                    per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


acid = cell.stock(cytosol, "hydroxyindoleacetate", U)
parts: tuple[Component, ...] = (
    CytosolicIndoleAcid(enzyme=active, substrate=aldehyde, amine=apal, betaine=tmabal,
                        donor=nad, spent=nadh, product=acid),
)
start: dict[Stock, Quantity] = {acid: 0 * U}
