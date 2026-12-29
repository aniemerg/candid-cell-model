"""Centrosomal SFI1 recruitment partitions the PEX5 deubiquitylase.

A8K8P3. PMID 31197030 reports SFI1-dependent localization of USP9X
and stabilization of STIL in mammalian cells. Resolve removal of
the final ubiquitin on an accessible STIL cohort. No chain-length
distribution assumed. Use existing free USP9X and ubiquitin, with
the same free-enzyme production and retirement.

Vary available centrosomal SFI1 sites at matched conjugate inputs.
Compare PEX5 release and ubiquitin supply for UBA6. Count one SFI1
and USP9X in both complexes. Only busy holds a STIL and ubiquitin.
No change to centriole numbers inferred from released STIL.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_usp9x import ReleaseReceptor, usp9x, ubiquitin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentrosomalRecruitment(TransContact):
    source = "Assume a single 1/(U T) encounter and 2 T residence per SFI1 site."


class StilRecovery(ReleaseReceptor):
    source = (
        "Borrow PEX5 effective capture 2/(U T) and 2/T turnover for "
        "the final isopeptide hydrolysis, with buffered water. Require "
        "cleavage before kinase-independent scaffold departure."
    )


site, tether, tagged, busy, free = (cell.stock(cytosol, label, U) for label in (
    "centrosomal_sfi1_sites", "sfi1_usp9x", "centrosomal_stil_ub", "sfi1_usp9x_stil_ub", "released_stil",
))
parts: tuple[Component, ...] = (
    CentrosomalRecruitment(receptor=site, sites=usp9x, occupied=tether),
    Access(pool=tether).named("sfi1_usp9x_access"),
    StilRecovery(enzyme=tether, client=tagged, bound=busy, receptor=free, ub=ubiquitin),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, tether, tagged, busy, free)}
