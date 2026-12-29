"""R-HSA-5229010. CARM1 and PADI2 compete for the same H3R26.

PMIDs 11341840 and 11751582 for methylation. PMID 28485572 for
PADI2 deimination and adjacent K27 dependence. Use a pulse of exposed
R26 sites from permissive tails only. No joint K27 distribution is
available. Do not infer recruitment or direct transcription from R26.

Under equal active PADI2, CARM1 commitment to monomethylation reduces
the R26 available for ammonium release. Exclude methylated substrates
from deimination over this interval. Sum all four forms for R26 and
count two SAH per completed asymmetric dimethylation. Shared SAM use
can limit R17-dependent TDRD3 recruitment. The K18 gain is R17-specific.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_carm1 import active, sam, sah
from runs.contributions.l07_padi2 import active as pad, ammonium
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prmt1 import TypeITransfer
from runs.nuclear_inventory import cell, nucleus


class R26Transfer(TypeITransfer):
    source = "Assume basal R17 transfer scale 0.25/(U² T) for both steps."


class R26Conversion(Component):
    source = "PMID 28485572. Borrow nuclear PADI2 0.5/T at unit activity. Water buffered."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    convert = cycle(rate=k * enzyme * substrate,
                    per_cycle=[move(1, substrate, product), form(1, nitrogen)], publish_extent=True)


bare, mono, asymmetric, cit = (cell.stock(nucleus, "h3r26_" + state, U)
                               for state in ("accessible", "me1", "me2a", "cit"))
parts: tuple[Component, ...] = (
    R26Transfer(enzyme=active, donor=sam, spent=sah, substrate=bare, product=mono).named("r26_first"),
    R26Transfer(enzyme=active, donor=sam, spent=sah, substrate=mono, product=asymmetric).named("r26_second"),
    R26Conversion(enzyme=pad, substrate=bare, product=cit, nitrogen=ammonium),
    RemodelerAccess(pool=bare).named("h3r26_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bare, mono, asymmetric, cit)}
