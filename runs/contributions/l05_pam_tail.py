"""OmniPath Q8TAS1/P19021, PMIDs 10574929, 17081983,
19651622 and PMC2940467. Direct UHMK1 phosphorylation after
docking to the exposed PAM cytoplasmic tail. Count one mark
corresponding to experimental rat PAM-1 Ser949. Do not transfer
its coordinate to human splice variants. Use the full-length
membrane cohort only. No kinase access to luminal peptide.

At fixed hydroxylated ADM and UHMK1 supply vary kinase export
and compare AM2 activation and nuclear p27 export. Each PAM
excursion returns one site. Each marked return releases the
ATP-derived phosphate. Recover kinase in either compartment.
The PAL chemistry of l09_pam is unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l08_uhmk1 as k
from runs.contributions.l09_pam import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PamRecycling(Component):
    source = (
        "PMC2940467 and PMID 20374556 motivate slower entry into "
        "intraluminal vesicles for a marked tail. Assume this limits "
        "granule return, using twice the l09_pam 2 T transit time. "
        "Lump dephosphorylation with return, enzyme unknown. Rapid "
        "dock, transfer and release at p27 rate. Optional net kinase "
        "export and PAM cycling each suggested 0.1/T. Assume 1 T "
        "kinase re-entry. No PAM loss in the brief recycling pool."
    )
    nuclear: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    granule: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    export = parameter(0 / T, nonnegative=True)
    reentry = parameter(1 / T, nonnegative=True)
    traffic = parameter(0 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    fast = parameter(0.5 / T, nonnegative=True)
    slow = parameter(0.25 / T, nonnegative=True)
    out = flow(source=nuclear, target=local, rate=export * nuclear)
    back = flow(source=local, target=nuclear, rate=reentry * local)
    recover = flow(source=granule, target=endosome, rate=traffic * granule)
    modify = cycle(rate=transfer * local * endosome * atp,
                   per_cycle=[move(1, endosome, marked), move(1, atp, adp)], publish_extent=True)
    direct = flow(source=endosome, target=granule, rate=fast * endosome)
    delayed = cycle(rate=slow * marked, per_cycle=[move(1, marked, granule), form(1, pi)],
                    publish_extent=True)


local = cell.stock(cytosol, "active_uhmk1", U)
endosome = cell.stock(cytosol, "endosomal_pam", U)
marked = cell.stock(cytosol, "endosomal_pam_tail_phosphate", U)
route = PamRecycling(nuclear=k.enzyme, local=local, granule=active, endosome=endosome,
                     marked=marked, atp=k.atp_c, adp=k.adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, degradation(local, 0.1 / T, source="Assume same lifetime as nuclear UHMK1."),
    *(Access(pool=s).named(label) for s, label in (
        (k.enzyme, "nuclear_uhmk1_access"), (local, "local_uhmk1_access"),
        (active, "granule_pam_access"), (endosome, "endosomal_pam_access"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (local, endosome, marked)}
