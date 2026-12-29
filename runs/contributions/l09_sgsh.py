"""Track an exposed N-sulfated glucosamine terminus without 6-O sulfate.

R03 SGSH P51688 row 297614 GO:0016250 (IEA). Human HGSNAT structures
doi:10.1038/s41594-024-01315-5 support transmembrane use of cytosolic
acetyl-CoA. Count one chain per terminus. Acetylation leaves the chain
in the lumen and releases CoA on the cytosolic side. No soluble acetyl-CoA
pool is introduced in the lysosome.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l08_zinc import lysosome
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HeparanProcessing(Component):
    source = (
        "P51688 EC 3.10.1.1 then HGSNAT. Assume active mature sulfatase "
        "and membrane transferase, permissive acidity, water in excess. "
        "Use illustrative unsaturated kinetics at low load, matching "
        "the lysosomal mannosidase scale of 1 U/T at unit inputs."
    )
    sulfatase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    sulfated: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    acetyl_coa: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    acetylation = parameter(1 / (U * U * T), nonnegative=True)
    uncap = cycle(
        rate=hydrolysis * sulfatase * sulfated,
        per_cycle=[spend(1, sulfated), form(1, sulfate), form(1, exposed)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=acetylation * transferase * exposed * acetyl_coa,
        per_cycle=[spend(1, exposed), spend(1, acetyl_coa), form(1, spent), form(1, acetylated)],
        publish_extent=True,
    )


sgsh = cell.stock(lysosome, "active_sgsh", U)
hgsnat = cell.stock(lysosome, "active_membrane_hgsnat", U)
sulfated = cell.stock(lysosome, "hs_terminal_glcns", U)
exposed = cell.stock(lysosome, "hs_terminal_glcn", U)
acetylated = cell.stock(lysosome, "hs_terminal_glcnac", U)
sulfate = cell.stock(lysosome, "released_sulfate", U)
processing = HeparanProcessing(sulfatase=sgsh, transferase=hgsnat, sulfated=sulfated,
                               sulfate=sulfate, exposed=exposed, acetylated=acetylated,
                               acetyl_coa=donor, spent=coa)
parts: tuple[Component, ...] = (
    processing,
    *(synthesis(s, 0.1 * U / T, source="Assume delivery of 0.1 U/T mature enzyme.")
      for s in (sgsh, hgsnat)),
    *(degradation(s, 0.1 / T, source="Borrow 10 T Hex B lifetime.") for s in (sgsh, hgsnat)),
)
# Synthetic pulse smaller than the initial shared acetyl supply.
# Sulfate tracks uncapping, transfer extent tracks the competing donor debit.
start: dict[Stock, Quantity] = {
    sgsh: 1 * U, hgsnat: 1 * U, sulfated: 0.25 * U,
    exposed: 0 * U, acetylated: 0 * U, sulfate: 0 * U,
}
