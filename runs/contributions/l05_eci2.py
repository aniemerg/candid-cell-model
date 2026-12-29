"""O75521-2 RHEA:45900. PMID 10419495 shows human PECI acting
on cis-3-octenoyl-CoA and peroxisomal localization. Interpret
the DECR2 module's pooled isomerase as ECI2 in this comparison.
Add the cis substrate only. Assume dilute inputs alongside trans-3
and use the same 1/T forward hazard at unit enzyme. Pool compatible
chains after conversion. One retained acyl-CoA enters hydration
without an ACOX1 peroxide or DECR2 NADPH cost. Retain pooled loss
because hepatocyte gene-level half-lives (PMID 29449567) do not
resolve isoforms or calibrate T."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l01_decr2 import isomerase, peroxisome, enoyl, processing


class CisEntry(Component):
    source = __doc__
    cis: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    common: Stock = reads_amount(U)
    convert = flow(source=cis, target=common,
                   rate=processing.conversion * enzyme * cis, publish_total=True)


cis = cell.stock(peroxisome, "cis_3_enoyl_coa", U)
reaction = CisEntry(
    cis=cis,
    enzyme=isomerase,
    common=enoyl,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    cis: 0 * U,
}
