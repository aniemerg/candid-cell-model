"""Reactome R-HSA-432946. Supply beta-IPP and CDC42-GDP to compare
Par capture and branch recruitment with or without alpha-PIX recruitment.
Both docked pools retain one PIX and one IPP, only the second retains
an actinin dimer. Turnover acts only on mobile PIX.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_parvb_actinin import anchored
from runs.contributions.l02_parvin import free
from runs.contributions.l11_fgd5 import gdp, gtp
from runs.contributions.l10_cyclase import gtp as donor, gdp as displaced
from runs.contributions.l12_kalrn import inactive as rac_gdp
from runs.contributions.l11_armus import rac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PixDock(Component):
    source = (
        "PMID 15005707, affixin CH1 and alpha-PIX association and CDC42 "
        "activation in MDCK cells. Extrapolate to human beta-IPP. Allow "
        "recruitment after CH2 engages actinin (PMID 15159419), assuming "
        "CH1 remains accessible. Freeze scaffold remodeling until PIX "
        "release. Borrow beta-IPP actinin capture and release scales."
    )
    scaffold: Stock = reads_amount(U)
    pix: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=capture * scaffold * pix,
                 per_cycle=[spend(1, scaffold), spend(1, pix), form(1, active)])
    leave = cycle(rate=release * active,
                  per_cycle=[spend(1, active), form(1, scaffold), form(1, pix)])


class PixExchange(Component):
    source = (
        "PMID 15005707 reports both CDC42 and RAC1 activation in MDCK "
        "cells. Assume competing GDP substrates at equal 1 U half-scales. "
        "Borrow FGD5 and Kalirin unit exchange in the dilute limit. "
        "CDC42 uses the FGD5 buffered nucleotide convention. RAC1 uses "
        "one free GTP and returns GDP before l12_kalrn reset. Compare "
        "PAK3 capture and Par access at fixed PIX and variable RAC1."
    )
    mobile: Stock = reads_amount(U)
    simple: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    rac_off: Stock = reads_amount(U)
    rac_on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    pix_access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    substrate_access = share(off, capacity=ceiling * off, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _available = (simple + joint) * half / (half + off + rac_off)
    activate = flow(source=off, target=on, rate=activity * _available * off,
                    publish_total=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=exchange * _available * rac_off * donor,
                 per_cycle=[move(1, rac_off, rac_on), move(1, donor, released)], publish_extent=True)


pix = cell.stock(cytosol, "mobile_arhgef6", U)
simple = cell.stock(cytosol, "cpx10314_arhgef6", U)
joint = cell.stock(cytosol, "cpx10314_actinin_arhgef6", U)
parts: tuple[Component, ...] = (
    PixDock(scaffold=free, pix=pix, active=simple).named("ipp_pix"),
    PixDock(scaffold=anchored, pix=pix, active=joint).named("ipp_actinin_pix"),
    PixExchange(mobile=pix, simple=simple, joint=joint, off=gdp, on=gtp,
                rac_off=rac_gdp, rac_on=rac, donor=donor, released=displaced),
    synthesis(pix, 0.1 * U / T, source="Match 1 U mobile FGD5 reference without docking."),
    degradation(pix, 0.1 / T, source="Borrow FGD5 10 T lifetime for mobile alpha-PIX."),
)
start: dict[Stock, Quantity] = {pix: 1 * U, simple: 0 * U, joint: 0 * U}
