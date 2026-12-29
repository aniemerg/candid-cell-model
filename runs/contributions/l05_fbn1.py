"""R-HSA-2129357. Select FBN1. PMID 9817919 supports furin-type
processing and PMC4104899 links C-terminal removal to incorporation
in dermal fibroblast microfibrils. Assume postsecretion surface FURIN,
adequate calcium and prior N-terminal processing. Use full chains,
independent of isolated ER EGF reporters. Borrow 1 T unit capture
and single cut from GAS6, with buffered water. Assume incorporation
in 2 T on permissive matrix exposes one alpha5 site per chain.
Compare integrin retention and MMP2 capture at matched precursor.
Count sequestered convertase until cleavage and one C-terminal
fragment for each cleaved chain including deposited material.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount
from runs.contributions.l02_col23_surface import enzyme
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gas6 import GlaProcessing
from runs.contributions.l12_fbn1 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibrillinCleavage(GlaProcessing):
    source = __doc__


class MicrofibrilEntry(Component):
    source = __doc__
    chain: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    # Distinct contact counts on the same deposited chain. No second
    # molecule. Assume temporary integrity of the N-terminal region
    # even after local loss of the integrin epitope.
    amino: Stock = reads_amount(U)
    deposition = parameter(0.5 / T, nonnegative=True)
    incorporate = cycle(rate=deposition * chain,
                        per_cycle=[move(1, chain, exposed), form(1, amino)],
                        publish_extent=True)


pro, held, mature, fragment = (
    cell.stock(cytosol, name, U) for name in (
        "external_profbn1_c", "profbn1_surface_furin", "soluble_mature_fbn1", "fbn1_c_propeptide",
    )
)
amino = cell.stock(cytosol, "matrix_fbn1_amino_sites", U)
parts: tuple[Component, ...] = (
    FibrillinCleavage(pro=pro, enzyme=enzyme, held=held, mature=mature, peptide=fragment),
    MicrofibrilEntry(chain=mature, exposed=sites, amino=amino),
    # These N-terminal sites are claimed by MFAP2 and fibulin-2 (l05_mfap2,
    # l01_fbln2_fbn1), by ADAMTSL4, ADAMTSL6 and ADAMTS10, and now by
    # fibulin-5 (l12b_fbn1_fbln5), with no allocation policy among them.
    # Add the one policy here, in the owner's file, at two uses per T.
    Access(pool=amino).named("matrix_fbn1_amino_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pro, held, mature, fragment, amino)}
