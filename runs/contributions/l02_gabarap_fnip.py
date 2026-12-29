"""PMID 34597140, UniProt Q9P278. Membrane-conjugated GABARAP
captures FLCN-FNIP through the FNIP interaction motif. Select the
lysosome-facing cohort. Supply already conjugated sites separately
from mobile kinesin adaptors. No inference that soluble GABARAP or
LC3 has the same effect. Count one lipidated unit per site.

At fixed FLCN input vary conjugated sites and compare RagC GDP
formation and RagD turnover. Hold one intact GAP per complex until
release, excluding access to either Rag. Use l09_rragd allocation.
The shared GAP pools FNIP isoforms, so select a FNIP2-only pulse
when attributing the effect to that paralog.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l11_rragc import gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FolliculinRetention(ProteoglycanRetention):
    source = (
        "Assume capture on the 1 T Rag reaction scale at unit sites "
        "and 2 T residence. Hold conjugation fixed over this interval."
    )


sites = cell.stock(cytosol, "lysosome_conjugated_gabarap", U)
held = cell.stock(cytosol, "lysosome_gabarap_fnip_flcn", U)
parts: tuple[Component, ...] = (
    FolliculinRetention(core=gap, partner=sites, bound=held, off=0.5 / T),
)
start: dict[Stock, Quantity] = {sites: 0 * U, held: 0 * U}
