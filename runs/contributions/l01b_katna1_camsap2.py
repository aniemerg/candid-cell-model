"""UPB-O75449-Q08AD1. Katanin trims the CAMSAP2 patch on a free minus end.

PMID 24486153 (Jiang et al. 2014, Dev Cell; in vitro reconstitution
and cultured human cells) reports that CAMSAP2 and CAMSAP3 are
deposited on growing minus ends as stabilizing stretches, that
katanin binds them, and that katanin limits stretch length. PMID
10751153 describes the p60 catalytic and p80 targeting subunits. PMID
28386021 concerns the ASPM-katanin complex at spindle poles and is
not used here. No rate for stretch shortening was measured in cells.

The CAMSAP2-decorated end is the state that matters: it is where
active KATNA1 rings (l01_katanin active) are assumed to act, and the
substrate that responds is the protected terminal patch (l12_camsap2
protected). l12_katanin_camsap3 already applies this to CAMSAP3 ends.
Apply the same single-patch shortening to CAMSAP2 so both family
members answer to the one katanin pool. One event returns the end to
the unprotected pool, frees one CAMSAP2 and releases the one lattice
dimer that the patch had reserved into soluble tubulin (l06_ift74),
for one effective ATP. Fewer protected ends then reach the Golgi
AKAP450 and myomegalin tether or CCDC170.

Assumed: Golgi-anchored ends are out of reach, as junction-attached
CAMSAP3 ends are in l12_katanin_camsap3. A stretch is one patch, so
partial shortening is not resolved. The ring is retained. Hepatocyte
KATNA1 near 130000 copies per cell (PMID 35579278) is a whole-cell
total for the p60 chain and sets no ring amount here.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_katanin import active, adp_c, atp_c, phosphate_c, soluble
from runs.contributions.l12_camsap2 import end, factor, protected
from runs.contributions.l12_katanin_camsap3 import PatchShortening


class Camsap2PatchShortening(PatchShortening):
    source = (
        "PMID 24486153. Borrow the l12_katanin_camsap3 values unchanged: "
        "1/(U U T) extraction at unit ring, patch and ATP, one effective "
        "ATP per event with the molecular cost unknown. Illustrative."
    )


parts: tuple[Component, ...] = (
    Camsap2PatchShortening(ring=active, patch=protected, vacant=end, released=factor,
                           dimer=soluble, atp=atp_c, adp=adp_c,
                           pi=phosphate_c).named("l01b_katna1_camsap2_trim"),
)
# Compare Golgi-anchored ends, free CAMSAP2 and soluble tubulin across
# KATNA1 pulses at fixed end and CAMSAP2 input. Protected already holds
# the end, the CAMSAP2 and the dimer, so there is no second polymer debit.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {}
