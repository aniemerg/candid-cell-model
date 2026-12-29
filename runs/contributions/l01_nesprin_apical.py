"""CORUM 6683. PMID 19596800 links actin-binding nesprin-2
isoforms and meckelin to apical centrosome migration in polarizing
epithelium. Use a local mobile cohort separate from nuclear-envelope
SYNE2G. Neither hepatocyte total copies nor gene-level half-life
resolve this cohort. Follow the positioning proxy through IFT-A loading.

Compare basal CPLANE localization and tectonic recruitment at equal
TMEM67 and filament with varied apical nesprin. Count one linker and
one TMEM67 per occupied contact alongside FLNA and zone complexes.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_tmem67 import ApicalPositioning, apical, filament, mobile, basal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NesprinPositioning(ApicalPositioning):
    source = (
        "Assume one exchangeable actin-binding SYNE2 per TMEM67 "
        "opportunity, excluding simultaneous FLNA and tectonic capture. "
        "Borrow FLNA capture 1/(U T), residence 2 T and positioning "
        "1/(U² T) with nondepleting ACTB tracks. Stoichiometry and "
        "relative efficacy are unknown."
    )


linker = cell.stock(cytosol, "apical_actin_binding_syne2", U)
bound = cell.stock(cytosol, "apical_meckelin_syne2", U)
parts: tuple[Component, ...] = (
    NesprinPositioning(apical=apical, linker=linker, bound=bound, tracks=filament,
                       mobile=mobile, basal=basal),
)
start: dict[Stock, Quantity] = {linker: 0 * U, bound: 0 * U}
