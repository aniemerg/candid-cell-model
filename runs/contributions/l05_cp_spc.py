"""R-HSA-9988102, human CP (UniProt P00450). Treat the newly
completed soluble CP cohort as ER-targeted before signal cleavage.
This ordering pools cotranslational timing. Reuse the CDH1 signal
peptidase and its 1/T turnover, 1 U half response. The existing CP
precursor loss competes with processing up to a combined 2/T limit.

Human plasma CP glycopeptides (PMID 16321355) support four occupied
sites. Follow the first site only, assuming OST-A access and borrowing
1/(U^2 T) from TransferSite. No inference of full glycosylation, copper
loading or GPI-linked surface activity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_cp_loop import precursor, FactorAccess
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active
from runs.contributions.l02_ost import TransferSite, donor, carrier
from runs.contributions.l06_osta import active as ost
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CPSignalRemoval(CadherinSignalRemoval):
    source = __doc__


class CPFirstSite(TransferSite):
    source = __doc__


signal = cell.stock(cytosol, "er_cp_signal_peptide", U)
cleaved = cell.stock(cytosol, "er_cp_signal_cleaved", U)
modified = cell.stock(cytosol, "er_cp_first_glycan", U)
parts: tuple[Component, ...] = (
    FactorAccess(pool=precursor).named("cp_precursor_access"),
    CPSignalRemoval(enzyme=active, chain=precursor, product=cleaved, signal=signal),
    CPFirstSite(ost=ost, donor=donor, chain=cleaved, modified=modified, carrier=carrier),
)
start: dict[Stock, Quantity] = {signal: 0 * U, cleaved: 0 * U, modified: 0 * U}
