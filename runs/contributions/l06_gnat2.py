"""Optional cone pulse without rod inputs. At matched GCAP1 and
retinal cyclase compare GMP for GUK1 at equal total GNAT2, varying
initial GTP loading. Count occupied sites in both GNAT2 and PDE6
totals. Every reset retains GDP and releases Pi. Hydrolysis of
cyclic GMP produces linear GMP without a second phosphate release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_rho import cilium, phosphate_c
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import cgmp
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConeResponse(Component):
    source = (
        "P19087 RHEA:19669. Phosphodiesterase 6H, cone-specific "
        "inhibitor (scholars.unh.edu/mcbs_facpub/83). Assume two "
        "independent PDE6C:PDE6H site units per cone holoenzyme, "
        "one inhibitory contact relieved per bound GNAT2. Site "
        "independence is a limiting case (PMC3000964 discussion). "
        "Borrow rod 1 T reset and recruitment at unit inputs, half "
        "rod clearance per site. Rapid nucleotide exchange with bulk, "
        "buffered water. Omit GDP reloading during this single pulse."
    )
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    clearance = parameter(0.5 / (U * T), nonnegative=True)
    engage = cycle(rate=binding * loaded * site,
                   per_cycle=[move(1, site, occupied), spend(1, loaded)])
    basal = cycle(rate=hydrolysis * loaded, per_cycle=[move(1, loaded, spent), form(1, pi)])
    reset = cycle(rate=hydrolysis * occupied,
                  per_cycle=[move(1, occupied, site), form(1, spent), form(1, pi)], publish_extent=True)
    open_ring = flow(source=cyclic, target=linear, rate=clearance * occupied * cyclic, publish_total=True)


loaded, spent, site, occupied = states = tuple(cell.stock(cilium, name, U) for name in (
    "gnat2_gtp", "gnat2_gdp", "pde6c_pde6h_sites", "gnat2_gtp_pde6c_pde6h",
))
parts: tuple[Component, ...] = (
    ConeResponse(loaded=loaded, spent=spent, site=site, occupied=occupied,
                 pi=phosphate_c, cyclic=cgmp, linear=gmp),
    Access(pool=site).named("cone_pde6_access"),
    synthesis(site, 0 * U / T, source="Optional delivery of assembled cone PDE6 in site equivalents."),
    degradation(site, 0.1 / T, source="Borrow rod PDE6 free lifetime and protection."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
