"""Pol III transcription supplies 7SL to both SRP assembly orders.
Include one transcript per downstream SRP through cargo docking.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions import l07_pol3 as pol
from runs.contributions.l05_srp_alternatives import rna as transcript
from runs.nuclear_inventory import cell, nucleus

sites = cell.stock(nucleus, "rn7sl_ready_sites", U)
writing = cell.stock(nucleus, "pol3g_rn7sl", U)
# PMID 2323574 human 7SL transcription in extracts. Assume promoter
# factors permissive and POLR3G competent. Approximate four tRNA
# lengths at the l07_pol3 transit rate, with rapid end processing.
parts: tuple[Component, ...] = (
    pol.PolIIITranscription(free=pol.pol3g, template=sites, engaged=writing,
                            opened=pol.ac.opened, closed=pol.ac.closed, precursor=transcript,
                            completion=0.5 / T).named("transcribe_rn7sl"),
)
start: dict[Stock, Quantity] = {sites: 0 * U, writing: 0 * U}
