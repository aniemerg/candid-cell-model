"""A hepatic LRH-1 response connects FXR-induced SHP to BMAL1.

Q15466 PMID 27427832 reports mouse liver occupancy and human BMAL1
promoter reporter activation by LRH-1 with SHP repression. Assume
a permissive hepatic locus. Count the existing ARNTL vacancy as a
single initiation slot shared by distinct regulatory elements, without
claiming overlap of the LRH-1 site and ROREs. Capture SHP after LRH-1
binding as well as allowing prior sequestration by l10_fxr.

At equal LRH-1 compare FXR-driven SHP supply and variable PRKCZ.
Follow BMAL1 translation, CK2 use and CLOCK pairing along with
LRH-1 left for CYP7A1. Count one LRH-1 in each new footprint and
one SHP in each masked state, with one phosphate on the T55 branch.
Release SHP before receptor exchange. No extra promoter weight.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_shp_t55 import tagged
from runs.contributions.l10_fxr import ShpMask, lrh1, shp
from runs.nuclear_inventory import cell, nucleus


class LrhClockSite(bm.ROREBinding):
    source = "PMID 27427832. Borrow RORA open-site 1/(U T) capture and 2 T residence."


class LrhClockOutput(bm.ArntlOutput):
    source = "Use the RORA completion weight for unmasked LRH-1 with other coactivators permissive."


bound, silent, marked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "arntl_lrh1", "arntl_lrh1_shp", "arntl_lrh1_shp_t55p",
))
parts: tuple[Component, ...] = (
    LrhClockSite(free=lrh1, vacant=bm.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=bound).named("arntl_lrh1_access"),
    ShpMask(reader=shp, free=bound, bound=silent).named("arntl_shp_mask"),
    ShpMask(reader=tagged, free=bound, bound=marked, association=2 / (U * T)).named("arntl_t55_mask"),
    LrhClockOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=bm.message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
