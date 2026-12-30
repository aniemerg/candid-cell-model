"""Finite ER N-glycan supply and client triage for existing HeLa delivery.

Generate the compact client definitions with python -m runs.hela.er_glycans.
The live cell uses the table of sentinel sites and relative kinetic choices.
The donor modules remain independently selectable and are read as source
data during regeneration.
"""

import argparse
import ast
import csv
from dataclasses import dataclass
from functools import cache
import math
from pathlib import Path
import re

import numpy as np

from . import folding, lectin, promotion


GENES = (
    ("DPAGT1", "Q9H3H5"), ("ALG13", "Q9NP73"), ("ALG14", "Q96F25"),
    ("DPM1", "O60762"), ("DPM3", "Q9P2X0"), ("ALG5", "Q9Y673"),
    ("DOLPP1", "Q86YN1"), ("GMPPB", "Q9Y5P6"), ("GMPPA", "Q96IJ6"),
    ("STT3A", "P46977"), ("STT3B", "Q8TCJ2"), ("OSTC", "Q9NRP0"),
    ("RPN1", "P04843"), ("RPN2", "P04844"), ("DDOST", "P39656"), ("DAD1", "P61803"),
    ("MOGS", "Q13724"), ("GANAB", "Q14697"), ("PRKCSH", "P14314"),
    ("UGGT1", "Q9NYU2"), ("UGGT2", "Q9NYU1"), ("ENTPD5", "O75356"),
)
DONORS = ("llo_u", "dol_p_u", "dol_pp_u")
INDEX = {name: i for i, name in enumerate(DONORS)}
TABLE = Path(__file__).with_name("er_glycan_clients.tsv")
GLUCOSE = 3
GLCNAC = 2
MANNOSE = 9
LLO_CARBON = 6 * (GLUCOSE + MANNOSE) + 8 * GLCNAC
TRIMMED_CARBON = 6 * MANNOSE + 8 * GLCNAC


@dataclass(frozen=True)
class Client:
    gene: str
    accession: str
    residues: int
    site: str
    reported_sites: int
    cleavable: bool
    capture: float
    release: float
    transition: float
    escape: float
    transfer: float
    lectin_route: str
    lectin_bypass: float
    uggt1: bool
    uggt2: bool
    rebind: float
    source: str
    lectin_source: str
    blocked: str


@cache
def clients() -> tuple[Client, ...]:
    with TABLE.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    for row in rows:
        for key in ("residues", "reported_sites"):
            row[key] = int(row[key])
        for key in ("capture", "release", "transition", "escape", "transfer", "lectin_bypass", "rebind"):
            row[key] = float(row[key])
        for key in ("cleavable", "uggt1", "uggt2"):
            row[key] = row[key] == "True"
    return tuple(Client(**row) for row in rows)


def client_cohorts() -> tuple[tuple[str, str], ...]:
    """Exact HeLa matches with an existing ER route, plus dedicated TFRC."""
    return tuple(
        (row.gene, row.accession) for row in clients()
        if not row.blocked and (row.gene in folding.OST_CLIENTS or row.gene == "TFRC")
    )


def _call_data(root, path, name):
    source = path.relative_to(root).as_posix()
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=source)
    call, = (
        node for node in ast.walk(tree)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == name
    )
    return ast.get_docstring(tree), call, f"{source}:{call.lineno}"


def _client(root, path, catalog, abundance):
    doc, ost, source = _call_data(root, path, "er_glycosylation")
    kw = {node.arg: node.value for node in ost.keywords}
    header = re.match(r"Human\s+(\S+)\s+\(([A-Z0-9]+)\)", doc or "")
    gene = ast.literal_eval(ost.args[0])
    accession = header.group(2) if header is not None else ""
    site_count = re.search(r"among (\d+) reported site", doc or "")
    reported = int(site_count.group(1)) if site_count is not None else 1
    transition = promotion._rate(kw["transition"], 0, -1)
    site = "sentinel:early_or_late" if transition else "sentinel:late"
    protein = catalog.get(gene)
    entries = abundance.get(accession, ())
    residues = int(entries[0]["aa"]) if len(entries) == 1 else 0
    blocked = ""
    if header is None or header.group(1) != gene:
        blocked = "Donor gene/accession unresolved"
    elif protein is None or protein.status not in ("extra", "named"):
        blocked = protein.reason if protein is not None else "No exact HeLa expression binding"
    elif protein.accession != accession or not residues:
        blocked = "Frozen HeLa accession differs or precursor length is unavailable"
    else:
        completion = promotion._rate(kw["completion"], 0, -1)
        if completion != 1.0 and not math.isclose(completion * residues, 400.0):
            blocked = "Frozen HeLa precursor length differs"

    lectin_path = path.with_name(path.name.replace("bl_ost_", "bl_lectin_"))
    lectin_source, lectin_route = "", ""
    bypass, rebind = 0.0, 0.0
    paralogs = ()
    if lectin_path.is_file():
        doc, lectin, location = _call_data(root, lectin_path, "passage")
        label = re.match(r"Human\s+(\S+)\s+\(([A-Z0-9]+)\)", doc or "")
        if label is not None and label.groups() == (gene, accession) and ast.literal_eval(lectin.args[0]) == gene:
            lectin_source = location
            lk = {node.arg: node.value for node in lectin.keywords}
            lectin_route = ast.literal_eval(lk["route"])
            bypass = promotion._rate(lk["bypass"], 0, -1)
            paralogs = ast.literal_eval(lk["paralogs"])
            rebind = promotion._rate(lk["rebind"], -1, -1)
    return Client(
        gene, accession, residues, site, reported, ast.literal_eval(kw["cleavable"]),
        promotion._rate(kw["capture"], -1, -1), promotion._rate(kw["release"], 0, -1),
        transition, promotion._rate(kw["escape"], 0, -1), promotion._rate(kw["transfer"], -1, -1),
        lectin_route, bypass, 1 in paralogs, 2 in paralogs, rebind, source, lectin_source, blocked,
    )


def generate(root, output):
    frozen = root / "calibration/hela/frozen"
    abundance = promotion._groups(frozen, "abundance/copies.csv.gz", "accession")
    catalog = promotion.bindings()
    rows = [
        _client(root, path, catalog, abundance)
        for path in sorted((root / "runs/contributions").glob("bl_ost_*.py"))
    ]
    # TFRC retains its dedicated immature pool. Human receptor mutagenesis
    # in NIH-3T3 and CHO found Asn727 necessary for efficient surface
    # delivery. At 33 residues from the end, assign its one sentinel
    # to the late window, as in the 50 aa donor rule.
    # https://www.sciencedirect.com/science/article/pii/S002192581831456X
    # https://doi.org/10.1021/bi962884y
    rna = promotion._groups(frozen, "transcripts/stocks.csv.gz", "gene_symbol")
    receptor, = abundance["P02786"]
    blocked = "" if receptor["gene"] == "TFRC" and len(rna["TFRC"]) == 1 else "No exact HeLa TFRC input"
    rows.append(Client(
        "TFRC", "P02786", int(receptor["aa"]), "Asn727:late", 3, False, 1.0, 1.0,
        0.0, 1.0, 1.0, "", 0.0, False, False, 0.0,
        "https://www.sciencedirect.com/science/article/pii/S002192581831456X", "", blocked,
    ))
    if len({row.gene for row in rows}) != len(rows):
        raise ValueError("More than one donor sentinel for an ER client")
    rows.sort(key=lambda row: row.gene)
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(Client.__dataclass_fields__),
                                delimiter="\t", quoting=csv.QUOTE_ALL, lineterminator="\n")
        writer.writeheader()
        writer.writerows(vars(row) for row in rows)
    return rows


def saturation(value, half):
    return value / (value + half)


def divide(top, bottom):
    return np.divide(top, bottom, out=np.zeros_like(top), where=bottom > 0.0)


@dataclass(frozen=True)
class Gate:
    donor_fraction: float
    delivery_multiplier: np.ndarray
    tfrc_maturation_multiplier: float
    probability: np.ndarray
    delivery_fraction: np.ndarray


@dataclass(frozen=True)
class ErGlycanFlux:
    dstate_h: np.ndarray  # U/h per viable cell, including marked chain equivalents
    cyt_udp_glc_u_h: float
    cyt_udp_glcnac_u_h: float
    cyt_udp_u_h: float
    cyt_ump_u_h: float
    gdp_man_u_h: float  # correction to the existing Q GDP-Man balance
    gtp_u_h: float
    gdp_u_h: float  # includes GDP from the existing QTMan flux
    ppi_u_h: float
    readouts: dict[str, float]


@dataclass(frozen=True)
class Parameters:
    # Carrier in accessible ER membrane amount units. These are scenario
    # amounts in U. No membrane surface-density measurement is implied.
    llo_u: float = 2.0
    dol_p_u: float = 3.0
    dol_pp_u: float = 0.3
    llo_half_u: float = 0.50
    llo_access_h: float = 24.0
    # Fold the native multi-step LLO assembly into one carrier service.
    # The effective per-site ceiling and donor half-points are assumptions.
    llo_per_site_h: float = 720.0
    dolpp_turnover_h: float = 360.0
    # Man1P is a buffered open boundary representing MPI/PMM2 and
    # other unresolved pentose/hexose routing. GMPPB still spends live GTP.
    man1p_u: float = 25.0
    gmppb_turnover_h: float = 180.0
    # Illustrative fraction of glycan-bearing lectin clients that need
    # one retry. Donor paralog choices limit which clients recruit UGGT.
    repeat_fraction: float = 0.10
    uggt_turnover_h: float = 90.0
    entpd5_turnover_h: float = 120.0
    # Asn727 mutant TFRC is retained in the ER in the cited construct.
    # Use a residual maturation path for the single-site approximation.
    tfrc_bypass_fraction: float = 0.15

    def __post_init__(self):
        if not all(math.isfinite(x) and x >= 0.0 for x in vars(self).values()):
            raise ValueError("Expected finite nonnegative ER amounts and rates")
        if min(self.llo_half_u, self.llo_u) <= 0.0 or max(self.repeat_fraction, self.tfrc_bypass_fraction) > 1.0:
            raise ValueError("Expected positive LLO reference values and fractions in [0, 1]")


class ErGlycans:
    """One donor inventory with marked subsets of already translated proteins."""

    donor_count = len(DONORS)
    client_slice = slice(donor_count, None)

    def __init__(self, program, delayed_genes, p=Parameters(), *, er_genes=None, accessions=None,
                 reference_u=None):
        self.p = p
        self.delayed_genes = tuple(delayed_genes)
        self.available = all(gene in program.genes for gene, _ in GENES)
        physical_er = {
            gene for gene, route in folding.client_routes(delayed_genes).items() if route == "er"
        } if er_genes is None else set(er_genes)
        choices = {row.gene: row for row in clients() if not row.blocked} if self.available else {}
        indices, selected = [], []
        for index, gene in enumerate(program.genes):
            row = choices.get(gene)
            if row is None or not math.isclose(program.length[index], row.residues):
                continue
            if gene != "TFRC" and (gene not in physical_er or gene not in self.delayed_genes):
                continue
            if accessions is not None and accessions.get(gene) != row.accession:
                continue
            indices.append(index)
            selected.append(row)
        self.indices = np.asarray(indices, dtype=np.intp)
        self.clients = tuple(selected)
        self.genes = tuple(row.gene for row in selected)
        self.size = self.donor_count + len(selected) if self.available else 0
        self.state_names = (*DONORS, *(f"{gene}_n_glycan_u" for gene in self.genes)) if self.size else ()
        self._tf = self.genes.index("TFRC") if "TFRC" in self.genes else None
        self._regular = np.array([i for i, gene in enumerate(self.genes) if gene != "TFRC"], dtype=np.intp)
        self.delivery_indices = np.array(
            [self.delayed_genes.index(self.genes[i]) for i in self._regular], dtype=np.intp,
        )
        self.loss_h = program.intrinsic[self.indices]
        self._total_u = program.chains[self.indices] / program.c.copies_per_u
        self._growth = program.c.growth
        self.reference_active_u = reference_u if reference_u is not None else {
            gene: program.chains[i] / program.c.copies_per_u
            for i, gene in enumerate(program.genes) if gene in dict(GENES)
        }
        self._ost_reference = self._ost_sites(self.reference_active_u)
        self._trim_reference = self._trim_sites(self.reference_active_u)
        self._paths_need_donor = np.array(
            [self.genes[i] not in folding.OST_CLIENTS for i in self._regular], dtype=bool,
        )
        self._lectin = np.array([bool(row.lectin_route) for row in selected], dtype=bool)
        self._capture = np.array([row.capture for row in selected])
        self._release = np.array([row.release for row in selected])
        self._transfer = np.array([row.transfer for row in selected])
        self._miss_early = np.array([row.transition for row in selected])
        self._miss_late = np.array([row.escape for row in selected])
        self._binding = np.array([[row.rebind * row.uggt1, row.rebind * row.uggt2]
                                  for row in selected]).reshape(-1, 2).T
        self._triage_fraction = 1.0 / (1.0 + 2.0 * np.array([row.lectin_bypass for row in selected]))
        self._reports = tuple(
            (self.genes.index(gene), gene) for gene in ("TFRC", "SORT1", "CDH1", "DNASE2", "APMAP")
            if gene in self.genes
        )

    @staticmethod
    def _ost_sites(active_u):
        common = min(max(0.0, active_u.get(gene, 0.0)) for gene in ("RPN1", "RPN2", "DDOST", "DAD1"))
        early = min(max(0.0, active_u.get(gene, 0.0)) for gene in ("STT3A", "OSTC"))
        late = max(0.0, active_u.get("STT3B", 0.0))
        arms = np.array((early, late))
        return arms * min(1.0, common / (early + late)) if early + late > 0.0 else arms

    @staticmethod
    def _trim_sites(active_u):
        return np.array((
            max(0.0, active_u.get("MOGS", 0.0)),
            min(max(0.0, active_u.get(gene, 0.0)) for gene in ("GANAB", "PRKCSH")),
        ))

    def gate(self, state, *, active_u):
        """Return additional grants for the existing generic and TFRC waits."""
        multiplier = np.ones(len(self.delayed_genes))
        fraction = np.zeros_like(multiplier)
        if not self.size:
            return Gate(1.0, multiplier, 1.0, np.empty(0), fraction)
        p = self.p
        donor = min(1.0, saturation(max(state[0], 0.0), p.llo_half_u) /
                    saturation(p.llo_u, p.llo_half_u))
        trimming = min(1.0, float(divide(self._trim_sites(active_u), self._trim_reference).min()))
        # FoldingProgram allocates OST and Lectin allocates CANX/CALR.
        # Its scalar donor factor is applied there to its OST clients.
        # Here MOGS/GANAB gate the downstream lectin clients. Only ER
        # routes outside FoldingProgram's OST class get an extra local
        # donor factor, so no delivery pays twice for one shortage.
        multiplier[self.delivery_indices] = (
            np.where(self._lectin[self._regular], trimming, 1.0)
            * np.where(self._paths_need_donor, donor, 1.0)
        )
        tfrc = 1.0
        if self._tf is not None:
            late = min(1.0, float(divide(self._ost_sites(active_u), self._ost_reference)[1]))
            tfrc = p.tfrc_bypass_fraction + (1.0 - p.tfrc_bypass_fraction) * donor * late
        probability = self._transfer_probability(max(0., state[0]), active_u)
        fraction[self.delivery_indices] = probability[self._regular]
        return Gate(donor, multiplier, tfrc, probability, fraction)

    def _transfer_probability(self, llo, active_u):
        early, late = divide(self._ost_sites(active_u), self._ost_reference)
        transfer = (llo / self.p.llo_u) * self._transfer
        # At a selected window, binding competes with escape, and an
        # occupied site either transfers or releases whole. Close this
        # short-lived encounter at its conditional completion probability.
        early_rate, late_rate = self._capture * early * transfer, self._capture * late * transfer
        p_early = divide(early_rate, early_rate + self._miss_early * (transfer + self._release))
        p_late = divide(late_rate, late_rate + self._miss_late * (transfer + self._release))
        p_early = np.where(self._miss_early > 0.0, p_early, 0.0)
        return p_early + (1.0 - p_early) * p_late

    def diagonal_h(self, growth_h):
        """Exact state Jacobian diagonal for the marked-client slice."""
        return -(self.loss_h + growth_h)

    def initial(self, *, active_u=None, delivered_u=None):
        if not self.size:
            return np.empty(0)
        active = self.reference_active_u if active_u is None else active_u
        totals = self._total_u if delivered_u is None else delivered_u[self.indices]
        marked = totals * self._transfer_probability(self.p.llo_u, active)
        return np.concatenate(((self.p.llo_u, self.p.dol_p_u, self.p.dol_pp_u), marked))

    def flux(
        self, state, *, delivered_u_h, active_u, cyt_udp_glc_u, cyt_udp_glcnac_u,
        gdp_man_u, gtp_u, qtman_u_h, growth_h, tfrc_delivery_u_h=0.0, intrinsic=None, probability=None,
    ):
        """Debit one donor per transferred site along the granted delivery."""
        if not self.size:
            return ErGlycanFlux(np.empty(0), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, {})
        p = self.p
        llo, dol_p, dol_pp = np.maximum(state[:self.donor_count], 0.0)
        udp_glc, udp_glcnac, mannose, gtp = map(
            lambda value: max(0.0, value), (cyt_udp_glc_u, cyt_udp_glcnac_u, gdp_man_u, gtp_u),
        )

        # l12_mpi and PMID 33986552, human GMPPB, use apparent
        # 11.45 µM Man1P and 12.13 µM GTP. Treat GMPPA as a product
        # sensor with an assumed 80 µM GDP-Man midpoint. The catalytic
        # plateau is a replaceable in-cell capacity.
        gmppb, gmppa = (max(0.0, active_u[gene]) for gene in ("GMPPB", "GMPPA"))
        inhibition = saturation(gmppa, gmppb) if gmppa + gmppb > 0.0 else 0.0
        charge_mannose = (
            p.gmppb_turnover_h * gmppb * saturation(p.man1p_u, 11.45) * saturation(gtp, 12.13)
            / (1.0 + inhibition * mannose / 80.0)
        )

        # l02_glycan, l10_dpm1, l02_alg5 and FEBS doi:10.1111/febs.16185.
        # Aggregate the completed LLO cycle. DPM and ALG5 load transient
        # carriers that return during extension. DPM2 and remaining ALG
        # stages are buffered. One Dol-P remains committed to each LLO
        # until OST releases Dol-PP and DOLPP1 restores the carrier.
        entry_sites = min(max(0.0, active_u[gene]) for gene in ("DPAGT1", "ALG13", "ALG14"))
        dpm = min(max(0.0, active_u[gene]) for gene in ("DPM1", "DPM3"))
        alg5 = max(0.0, active_u["ALG5"])
        llo_sites = min(entry_sites, dpm / 4.0, alg5 / 3.0)
        assemble = (
            p.llo_per_site_h * llo_sites * saturation(dol_p, 0.20)
            * saturation(udp_glc, 20.0) * saturation(udp_glcnac, 20.0) * saturation(mannose, 10.0)
        )
        recycle = p.dolpp_turnover_h * max(0.0, active_u["DOLPP1"]) * saturation(dol_pp, 0.20)

        arrivals = np.zeros(len(self.clients))
        arrivals[self._regular] = np.maximum(delivered_u_h[self.delivery_indices], 0.0)
        if self._tf is not None:
            arrivals[self._tf] = max(0.0, tfrc_delivery_u_h)
        offered = arrivals * (self._transfer_probability(llo, active_u) if probability is None else probability)
        accessible = p.llo_access_h * llo
        total_offered = float(offered.sum())
        marked = offered * (min(1.0, accessible / total_offered) if total_offered > 0.0 else 1.0)
        attached = float(marked.sum())

        # Adams et al. eLife 63997; l02_uggt2. Only donor-declared
        # re-entry clients can take a repeat. The reduced compartment
        # transports UDP-Glc in against UMP, transfers one glucose,
        # hydrolyzes luminal UDP via ENTPD5 and returns UMP once. A
        # completed repeat releases that extra glucose at deglucosylation.
        cycles = lectin.reglucosylate(
            marked, self._binding, self._triage_fraction, active_u, udp_glc,
            repeat_fraction=p.repeat_fraction, uggt_turnover_h=p.uggt_turnover_h,
            entpd5_turnover_h=p.entpd5_turnover_h,
        )
        repeat = cycles.total_u_h

        donor_dilution = growth_h * state[:self.donor_count]
        carrier_input = growth_h * (p.llo_u + p.dol_p_u + p.dol_pp_u)
        carrier_change = np.array((
            assemble - attached, recycle - assemble + carrier_input, attached - recycle,
        )) - donor_dilution
        marked_old = state[self.client_slice]
        loss = self.loss_h if intrinsic is None else intrinsic[self.indices]
        marked_loss = (loss + growth_h) * marked_old
        dstate = np.concatenate((carrier_change, marked - marked_loss))

        # Cytosolic DPAGT1 leaves one UMP. ALG13/14 releases one UDP,
        # and ALG5 releases three UDP. The five cytosolic and four
        # dolichol-mannose transfers each give one cytosolic GDP.
        udp_glc_change = -GLUCOSE * assemble - repeat
        udp_glcnac_change = -GLCNAC * assemble
        udp_change = 4.0 * assemble
        ump_change = assemble + repeat
        gdp_man_change = charge_mannose - MANNOSE * assemble - growth_h * gdp_man_u
        gdp = MANNOSE * assemble + max(0.0, qtman_u_h)
        glucose_out = GLUCOSE * attached + repeat
        sugar_carbon_input = LLO_CARBON * assemble + 6.0 * repeat
        # Full Glc3 carbon remains on LLO until transfer. At delivery
        # collapse trimming to Glc0Man9GlcNAc2 and account for free
        # glucose and glycan retirement through open compartment exits.
        carbon_change = LLO_CARBON * carrier_change[0] + TRIMMED_CARBON * (
            attached - float(marked_loss.sum())
        )
        carbon_output = 6.0 * glucose_out + LLO_CARBON * donor_dilution[0] + TRIMMED_CARBON * marked_loss.sum()
        readouts = {
            "er_glycan_clients": float(len(self.clients)),
            "er_llo_u": float(state[0]),
            "er_dol_p_u": float(state[1]),
            "er_dol_pp_u": float(state[2]),
            "er_glycan_marked_u": float(marked_old.sum()),
            "er_glycan_assemblies_u_h": assemble,
            "er_ost_transfer_u_h": attached,
            "er_uggt_reglucosylation_u_h": repeat,
            "er_uggt1_u_h": cycles.by_uggt_u_h[0],
            "er_uggt2_u_h": cycles.by_uggt_u_h[1],
            "er_gmppb_u_h": charge_mannose,
            "er_glucose_release_u_h": glucose_out,
            "er_glycan_retired_u_h": float(loss @ marked_old),
            "er_glycan_diluted_u_h": growth_h * float(marked_old.sum()),
            "er_carrier_residual_u_h": float(carrier_change.sum() + donor_dilution.sum() - carrier_input),
            "er_uridine_residual_u_h": udp_glc_change + udp_glcnac_change + udp_change + ump_change,
            "er_guanine_residual_u_h": (
                gdp_man_change - charge_mannose + gdp - qtman_u_h + growth_h * gdp_man_u
            ),
            "er_carbon_residual_u_h": float(carbon_change + carbon_output - sugar_carbon_input),
        }
        for index, gene in self._reports:
            readouts[f"er_{gene}_n_glycan_u"] = float(marked_old[index])
            readouts[f"er_{gene}_n_glycan_u_h"] = float(marked[index])
        return ErGlycanFlux(dstate, udp_glc_change, udp_glcnac_change, udp_change, ump_change,
                            gdp_man_change, -charge_mannose, gdp, charge_mannose, readouts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=TABLE)
    args = parser.parse_args()
    rows = generate(promotion.ROOT, args.output)
    compatible = sum(not row.blocked for row in rows)
    retained = sum(not row.blocked and (row.gene in folding.OST_CLIENTS or row.gene == "TFRC")
                   for row in rows)
    print(f"{args.output}: {retained} existing routes, {compatible} HeLa matches, {len(rows)} sentinels")


if __name__ == "__main__":
    main()
