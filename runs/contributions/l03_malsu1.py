"""Q96EH3 PMID 28892042, R-HSA-9937403. Each protected
large subunit carries MALSU1 with L0R8F8 (the MIEF1 upstream
ORF product) and NDUFAB1. Resolve assembly of the pair used
by l03_stall_split. Treat the pair as a reversible reservation
prior to 39S binding, without asserting obligatory order in vivo.
Only l03_mtrfr releases the rescued subunit for translation.

GP-O14561-1902775. PMID 34135318 (Itoh, Rorbach and colleagues 2021,
cryo-EM of mitoribosomes from human cell lines, abstract read) resolves
consecutive steps of mt-LSU biogenesis and is the primary evidence for
NDUFAB1 in that process. The carrier was named in this module's text
but never taken from a pool, so MALSU1 pairing was free of it. Now the
pair takes one NDUFAB1 from the shared matrix pool of l10_acp to become
the competent module, and returns it when the pair comes apart.

So anti-association competes with complex I assembly, which reserves
two carriers per set, and with fatty acid processing visits, for the
same NDUFAB1. Scarce carrier leaves stalled 39S unprotected and slows
its rescue, while heavy ribosome rescue withholds carrier from complex
I. NDUFAB1 is counted free, in processing, reserved in complex I and
in these modules.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mtrfr import scaffold
from runs.contributions.l10_acp import free as carrier
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class AntiAssociationPair(Component):
    source = (
        "Assume rapid folding after presequence import, one "
        "microprotein and one NDUFAB1 per MALSU1 (PMIDs 28892042 and "
        "34135318, membership only). Match the stalled 39S capture "
        "scale at unit partner, with two T residence. Binding is "
        "written second order in the two partners, so the carrier "
        "limits pairing as the microprotein does. Follow a closed "
        "supply pulse without subunit turnover."
    )
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * factor * partner * carrier / (1 * U),
                 per_cycle=[move(1, factor, paired), spend(1, partner), spend(1, carrier)],
                 publish_extent=True)
    leave = cycle(rate=off * paired,
                  per_cycle=[move(1, paired, factor), form(1, partner), form(1, carrier)],
                  publish_extent=True)


precursor = cell.stock(cytosol, "precursor_malsu1", U)
free = cell.stock(matrix, "free_malsu1", U)
partner = cell.stock(matrix, "free_mief1_microprotein", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("malsu1", precursor, free)
parts += (
    AntiAssociationPair(factor=free, partner=partner, paired=scaffold, carrier=carrier),
    Access(pool=scaffold).named("malsu1_pair_access"),
)
# At matched stalled 55S vary precursor and compare free NDUFAB1
# plus recovered 39S. Count one MALSU1 in free, paired, protected
# or rescue-bound form per imported chain after processing.
start.update({precursor: 0 * U, free: 0 * U, partner: 0 * U})
