"""UPB-P62942-Q04771. FKBP12 shields resting ALK2 from activation.

PMID 22484487 (Chaikuad et al. 2012, J Biol Chem; crystal structures
of the human ALK2 GS and kinase domains with FKBP12, and binding
assays): FKBP12 binds the GS domain of the unphosphorylated receptor
and holds the kinase in an inactive conformation, and disease
variants that weaken this contact signal without ligand. The GS
region is what the type II receptor phosphorylates, so the bound
receptor has to lose FKBP12 before it can be activated. No cellular
on or off rate is given.

Free active FKBP12 (l02_fkbp1a) binds one available ALK2 (l03_acvr2a)
reversibly. Shielded ALK2 is outside the pool that BMP9-occupied
ACVR2A activates (l03_acvr2a) and that BMP6 and BMP7 assemblies
recruit (l02_bmp6_acvr2a, l02_bmp7_acvr2a), so more FKBP12 slows
ALK2 activation and SMAD1 and SMAD5 marking. FKBP12 held on ALK2 is
unavailable to RyR3 (l12b_fkbp1a_ryr3) and escapes its first-order
loss. Proline exchange in l02_fkbp1a reads free FKBP12 only, so it
slows a little too. Already activated ALK2 is not rebound.

Assumed: 1:1, 1/(U T) encounter at unit partners and 2 T residence,
the generic contact scale in this cell. Both partners are present
from the start (1 U each), so this acts without any pulse and lowers
the resting ALK2 that existing BMP comparisons draw on. FKBP12 supply
and loss in l02_fkbp1a restore free FKBP12 to 1 U, and at 2 per U
association over release two thirds of resting ALK2 is then shielded.
That fraction is illustrative. Lower the association to weaken it.
Hepatocyte FKBP1A near 130000 copies per cell (PMID 35579278) is a
whole-cell total and is not converted to U. Count the pair once
toward ALK2 and once toward FKBP12.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_fkbp1a import enzyme as fkbp12
from runs.contributions.l03_acvr2a import alk2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GsDomainShield(Component):
    source = (
        "PMID 22484487 structure and binding. Rates assumed, not "
        "measured: 1/(U T) association and 0.5/T release. No "
        "phosphate is transferred and neither partner is consumed."
    )
    receptor: Stock = reads_amount(U)
    immunophilin: Stock = reads_amount(U)
    shielded: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * immunophilin,
                 per_cycle=[spend(1, receptor), spend(1, immunophilin), form(1, shielded)],
                 publish_extent=True)
    release = cycle(rate=dissociation * shielded,
                    per_cycle=[spend(1, shielded), form(1, receptor), form(1, immunophilin)])


shielded = cell.stock(cytosol, "alk2_fkbp1a", U)
parts: tuple[Component, ...] = (
    GsDomainShield(receptor=alk2, immunophilin=fkbp12,
                   shielded=shielded).named("l01b_acvr1_fkbp1a_shield"),
)
# Compare active ALK2 and phosphorylated SMAD1 after equal BMP9, BMP6 or
# BMP7 pulses across FKBP12 supply. Starts unshielded, so the first few T
# also show the approach to the shielded fraction.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {shielded: 0 * U}
