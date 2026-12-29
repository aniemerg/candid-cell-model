"""R-HSA-8951751. UBE2M takes NEDD8 from the same doubly loaded E1 as
UBE2F, and holds one more grip on it, so the two E2s compete for that
state.

Reactome takes NEDD8-UBA3:NAE1:NEDD8 plus AcM-UBE2M to their complex in
the cytosol. It is the companion of R-HSA-8951766, which l10b_e1_ube2f
implements for the other E2, and it needs the same doubly loaded E1: one
NEDD8 thioester-linked to the catalytic cysteine of UBA3 and one bound
in the adenylation site, which together reorient the ubiquitin-fold
domain of NAE1 and expose the cryptic E2-binding site.

The measured asymmetry between the two E2s. Huang et al. 2007 (Nature
445:394-8, PMID 17220875) trapped the activation complex with Ubc12,
that is UBE2M, and found two E2 binding sites that both depend on the
NEDD8 being thioester-linked to the E1: one unmasked by a large
conformational change of the E1, the other contributed directly by the
thioester-bound NEDD8 itself. Reactome records that UBE2M, unlike UBE2F,
additionally interacts directly with that covalently attached NEDD8.
Huang et al. 2004 (Nat Struct Mol Biol 11:927-35, PMID 15361859) showed
this E1-E2 interaction is required for optimal conjugation, and Huang et
al. 2009 (PMID 19250909) separates the clients: UBE2M serves the
RBX1-containing cullins, UBE2F serves CUL5:RBX2.

What this changes in the cell. l09_ube2m charged UBE2M in one lumped
step that let a free E2 take NEDD8 from any occupied E1 site. That step
is removed there and UBE2M charging now has its single owner here,
gated on the adenylation-site state that l10b_e1_ube2f declares and
fills from mature NEDD8 and ATP. Both E2s now draw on that one state,
which is what makes them compete: with the lumped steps, each E2 drew
on the occupied-site count independently and neither could starve the
other of a shared intermediate.

Which free partner becomes limiting, and what sees it. The doubly loaded
E1, counted as e1_adenylation_site_nedd8, which this module and
l10b_e1_ube2f both spend and which now carries a proportional share in
its owner's file. Behind it stands mature free NEDD8, since every
adenylation-site modifier costs one NEDD8 and one ATP, so NEDD8 supply
now sets the combined ceiling on both E2s rather than each separately.
Free UBE2M is the other limit, shared with its own idle retirement.
Downstream, the CRL3:KEAP1 neddylation of l09_ube2m reads the charged
E2 directly, and the CUL5:RBX2 and CUL9 routes of l09_ube2f and l09_cul9
now feel a UBE2M pulse through the shared E1 state.

Counts. One NEDD8 per charged E2, taken from the adenylation-site state,
exactly as in l10b_e1_ube2f, so the occupied-site count l10_uba3
maintains is unchanged and only the adenylation pocket empties.

Optional context. With the existing cohorts and a mature NEDD8 pulse,
compare charged UBE2M and charged UBE2F as the NEDD8 supply varies, then
raise free UBE2M alone and watch CUL5:RBX2 neddylation fall through the
shared E1 state. Implemented from the equations and parse-checked only.
No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter
from runs.contributions.l09_ube2m import free as free_ube2m, loaded as nedd8_ube2m
from runs.contributions.l10b_e1_ube2f import GatedE2Charging, second


class Ube2mCharging(GatedE2Charging):
    source = (
        "R-HSA-8951751, UBE2M P61081 on the NAE1 Q13564, UBA3 Q8TBC4 and "
        "NEDD8 Q15843 complex. Reuse the UBE2F charging of l10b_e1_ube2f "
        "unchanged in form and stoichiometry, so the two E2s differ only "
        "by their rate constant and their clients. Measured, PMID "
        "17220875 with Reactome's reading of it: UBE2M holds a third "
        "contact, directly on the thioester-linked NEDD8, that UBE2F does "
        "not. No association constant is reported for either E2, so the "
        "twofold rate constant here carries that direction and not its "
        "magnitude; it is the one assumed difference between the two. "
        "Measured but not applied: primary human hepatocytes hold about "
        "2.23e5 UBE2M and 2.57e4 UBA3 copies per cell (Niu et al., PMID "
        "35579278, EV2 Tab3 rows 4828 and 7528), so roughly nine E2 per "
        "E1 subunit. This cell starts one unit of each, which does not "
        "reflect that ratio; the copy numbers carry no ploidy, compartment "
        "or active fraction, and changing another module's starting "
        "amounts is left to their owners, so the figures sit here as the "
        "replaceable scale a later run should use."
    )
    rate_constant = parameter(2 / (U * T), nonnegative=True)


# Every stock here is owned elsewhere: free and charged UBE2M by
# l09_ube2m with its own supply, retirement and policies, and the
# adenylation-site state by l10b_e1_ube2f, which fills it and carries its
# share. This module declares no stock.
parts: tuple[Component, ...] = (
    Ube2mCharging(free=free_ube2m, second=second,
                  charged=nedd8_ube2m).named("l10b_gated_ube2m_charging"),
)
start: dict[Stock, Quantity] = {}
