"""Conditional receptor-assisted PCSK9 export alongside basal COPII capture.

Both requests spend the same mature ER client and coat, then feed the
same Golgi and LDLR sorting. The loaded state counts once in PCSK9,
SAR1A-GTP, SURF4 and coat totals. Compare free SURF4 and PCSK9 release
with or without a GDP-loaded SAR1A pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l09_pcsk9 as client
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import free
from runs.contributions.l11_sar1b import LipoproteinExit, gef, site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SelectedExport(LipoproteinExit):
    source = (
        "Q9NR31 RHEA:19669, PMID 36369712 SAR1A toward GTP at 37 C, "
        "38.1 nmol/h/mg in the reported assay. No mass-specific rate "
        "conversion to coat-bound enzyme. PMID 39531033 HEK293 SURF4 "
        "and TMED10-dependent PCSK9 export via SEC24A. Assume permissive "
        "TMED10 and SEC24A, no unique SAR1 paralog requirement. Reuse "
        "SAR1B switch cycle with one PCSK9 per particle slot, SEC12 "
        "exchange and effective SEC23-stimulated 1.6/T uncoating."
    )


class ExportAllocation(Component):
    source = "Assume two 0.9/T loading demands at unit partners."
    cargo: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ceiling = parameter(1.8 / T, nonnegative=True)
    cargo_access = share(cargo, capacity=ceiling * cargo, grant=proportional)
    receptor_access = share(receptor, capacity=ceiling * receptor, grant=proportional)


resting = cell.stock(cytosol, "sar1a_gdp", U)
active = cell.stock(cytosol, "er_sar1a_gtp", U)
loaded = cell.stock(cytosol, "pcsk9_surf4_sar1a_copii", U)
outbound = cell.stock(cytosol, "pcsk9_sar1a_route_outbound", U)
route = SelectedExport(gef=gef, resting=resting, active=active, gtp=gtp, gdp=gdp,
                       pi=phosphate_c, site=site, particle=client.mature, coat=free,
                       loaded=loaded, outbound=outbound, golgi=client.golgi)
parts: tuple[Component, ...] = (
    route, ExportAllocation(cargo=client.mature, receptor=site),
    # The SEC24C, SEC24D and SEC24A/B sorting routes and this one all spend
    # ER SAR1A-GTP. It carried no allocation policy for those simultaneous
    # draws; the owner holds the single ceiling for it.
    Access(pool=active).named("er_sar1a_gtp_access"),
    synthesis(resting, 0 * U / T, source="Supply a GDP-loaded SAR1A pulse only."),
    degradation(resting, 0.1 / T, source="Borrow SAR1B 10 T lifetime for the GDP form."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (resting, active, loaded, outbound)}
