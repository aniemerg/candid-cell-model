"""P01106. PMID 10606642 supports c-Myc activation of nucleolin
transcription via first-intron E-boxes. Select the MYC interpretation
of the shared MYC-family:MAX cohort. Model one effective intronic
occupancy per optional competent locus, reserving 0.001 U of residual
Pol II weight as in MIR9-3. Lump processing and message export.

Compare matched active MYC with absent and available NCL sites.
Each occupied site takes one dimer away from MIR9-3. Follow translated
cytosolic chains to NVL engagement or RIOK1-PRMT5 capture. Count
one newly made nucleolin per completion, including bound and modified
forms and free-chain loss. The optional response excludes basal NCL.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mir93_locus import dimer
from runs.contributions.l05_nucleolin import cargo
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NclOccupancy(NucleosomeContact):
    source = "PMID 10606642. Borrow MIR9-3 1/(U T) binding and 2 T residence."


class NclTranscript(MNTTemplate):
    source = "Assume one rapidly exported NCL RNA per occupied-template completion."


vacant = cell.stock(nucleus, "ncl_intron_available", U)
bound = cell.stock(nucleus, "ncl_intron_myc_max", U)
message, inactive, engaged = (
    cell.stock(cytosol, "ncl_myc_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, bound, message, inactive, engaged)}
parts: tuple[Component, ...] = (
    NclOccupancy(reader=dimer, free=vacant, bound=bound),
    NclTranscript(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("myc_ncl_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_myc_ncl"),
    pt.degradation(cargo, 0 / T, source="Closed pre-import pulse. Assume 0.1/T free loss for sustained supply."),
)
