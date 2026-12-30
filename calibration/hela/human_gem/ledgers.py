"""Convert matched well extents to reaction, element and capacity tables."""

import csv
from dataclasses import asdict

import numpy as np

from runs.hela_gem.adapter import Adapter, shared_cell
from runs.hela_gem.enzymes import ACTIVE_FRACTION, MULTIDOMAIN
from runs.hela_gem.network import NAMES, formula
from runs.hela_gem.report import write_csv, write_json
from runs.hela_gem.residues import INPUTS, MITO, _read, members, site_members
from runs.hela_gem.units import AA, MOLECULES_PER_FMOL


def terminal_paths(path):
    with path.open() as f:
        rows = {r["arm"]: r for r in csv.DictReader(f)}
    return {k: np.array([float(r[n]) for n in NAMES]) for k, r in rows.items()}


def catalogue(n, e, extents):
    """Gross throughput counts both directions on one common enzyme."""
    group = {rid: g for g in e.groups for rid in g.reactions}
    host = {
        "MAR05308": "host net Gln entry",
        "MAR05078": "host Gln reversal",
        "MAR05101": "host fast Gln access",
        "MAR03892": "host GLS",
    }
    for i, (rid, info) in enumerate(n.reactions.items()):
        g = group.get(rid)
        owner = host.get(rid, "GEM")
        if rid in ("MAR04873", "MAR04874"):
            owner = "effective host ammonia transfer and capture"
        if rid == "MAR02382":
            owner = "GEM effective glutathione export"
        if (
            any(name.startswith("charge_") and n.paths[i, j] for j, name in enumerate(NAMES))
            and rid != "MAR03977"
        ):
            owner = "GEM capacity and host translation debit"
        if rid == "MAR09737":
            owner = "GEM overflow"
        if rid == "MAR04002":
            owner = "residual host AK1"
        if g and g.family in ("MPC", "PDC", "CS", "MDH1", "MDH2"):
            owner = "residual " + g.family
        if not g and owner == "GEM":
            owner = "spontaneous" if rid == "MAR03820" else "open transport"
        used = [f"{name} {v:+g}" for name, v in zip(NAMES, n.paths[i], strict=True) if v]
        coefficients = n.s[:, i]
        row = dict(
            reaction_id=rid,
            name=info["name"],
            owner=owner,
            compartments="".join(sorted({n.keys[j][-2] for j in np.flatnonzero(coefficients)})),
            gpr=info["symbols"],
            family=g.family if g else "",
            participating_paths=" | ".join(used),
            source_lower_mmol_gDW_h=info["lb"],
            source_upper_mmol_gDW_h=info["ub"],
        )
        for arm, v in extents.items():
            row[arm + "_net_pmol"] = n.paths[i] @ v
            row[arm + "_gross_pmol"] = abs(n.paths[i]) @ v
        yield row


def transfers(n, extents):
    """All path endpoints, signed production before use at their boundaries."""
    for i in np.flatnonzero(np.any(n.net, axis=1)):
        key = n.keys[i]
        molecule = n.molecules[n.names[i]]
        counts = formula(molecule)
        row = dict(
            metabolite=n.names[i],
            name=key,
            original_formula=molecule["formula"],
            carbon=counts.get("C", 0),
            nitrogen=counts.get("N", 0),
            phosphorus=counts.get("P", 0),
            charge=counts["charge"],
        )
        for arm, v in extents.items():
            row[arm + "_made_minus_used_pmol"] = n.net[i] @ v
        yield row


def capacities(a, d):
    """Groups and active amounts at the start of the matched fed window."""
    for i, g in enumerate(a.enzymes.groups):
        row = dict(
            family=g.family,
            rule=g.kind,
            selected="|".join(g.genes),
            unquantified="|".join(g.unquantified),
            reactions="|".join(g.reactions),
            assumed_competent_fraction=ACTIVE_FRACTION,
            capacity_rule="largest domain use" if g.family in MULTIDOMAIN else "summed usage",
            baseline_chains="|".join(f"{v:.6g}" for v in g.copies),
            turnover_s_inv="|".join(f"{v:g}" for v in g.turnover_s),
            active_at_8h=d["active"][g.family],
            gross_capacity_fmol_h=d["capacity"][g.family],
        )
        if g.family == "LARS1":
            row.update(assumed_competent_fraction=1.0)
        if g.family == "PDC":
            row.update(
                turnover_s_inv=600.0,
                capacity_rule="per fully assembled PDC",
                assumed_competent_fraction=1.0,
            )
        if g.family == "AK1":
            row.update(
                turnover_s_inv="",
                capacity_rule="host Vmax less absolute net rate",
                assumed_competent_fraction="",
            )
        yield row


def site_owners(a):
    """One row per selected accession, even for shared complex subunits."""
    info = {r["accession"]: r for r in _read(INPUTS / "abundance/copies.csv.gz")}
    program = a.cell.program
    lookup = site_members(program)
    selected = {}
    for group in a.enzymes.groups:
        for gene in group.genes:
            selected.setdefault(gene, []).append(group.family)
    for gene in a.clearance.names:
        selected.setdefault(gene, []).append("UBA1" if gene == "UBA1" else "26S")
    for gene, families in sorted(selected.items()):
        member = lookup[gene]
        row = info[member.accession]
        i = program.names.index(member.cohort)
        copies = (
            program.chains[i]
            if member.cohort in program.genes
            else member.copies * program.c.size_scale
        )
        yield dict(
            gene=gene,
            accession=member.accession,
            groups="|".join(families),
            owner=member.cohort,
            studies=row["studies"],
            baseline_copies=copies,
            study_min=row["study_min"],
            study_max=row["study_max"],
            mass_Da=row["mass_Da"],
            residues_per_chain=member.length,
            representative_sequence=member.counts is not None,
            turnover_status=member.turnover_evidence,
            input_loss_h=member.loss_h,
            host_loss_h=program.intrinsic[i],
            host_birth_h=program.reference_birth[i],
        )


def cohort_table(a):
    b = a.cell.program
    seen = members()
    for i, name in enumerate((*b.names, MITO)):
        m = [k for k in seen if k.cohort == name]
        covered = a.composition.coverage.get(name, (0.0, 0.0))
        if name == MITO:
            synthesis, loss = a.composition.mt
            birth = b.mt_residues * (b.mt.intrinsic + b.c.growth)
            retired = b.mt_residues * b.mt.intrinsic
            mass = b.mt_mass
            message = None
        else:
            synthesis, loss = a.composition.new[i], a.composition.lost[i]
            birth = b.length[i] * b.budget_h[i]
            retired = b.length[i] * b.chains[i] * b.intrinsic[i]
            mass = b.mass[i]
            message = a.nt_per_message[i] * MOLECULES_PER_FMOL
        yield dict(
            cohort=name,
            accessions=len(m),
            sequence_matches=sum(k.counts is not None for k in m),
            reference_mass_pg=mass,
            template_nt=message,
            reference_synthesis_aa_h=birth,
            reference_retired_aa_h=retired,
            synthesis_coverage=covered[0],
            loss_coverage=covered[1],
            **{f"synthesis_{k}": v for k, v in zip(AA, synthesis, strict=True)},
            **{f"loss_{k}": v for k, v in zip(AA, loss, strict=True)},
        )


def ledgers(out, *, policy, interval, rtol, report):
    """Derive tables from the matched arm extents without an extra simulation."""
    import json

    from .genome_proteins import protein_table

    report("Projecting matched amounts onto reaction IDs and molecular formulas")
    matched = out / "matched"
    a = Adapter(shared_cell(), policy)
    n = a.net
    params = json.loads((matched / "parameters.json").read_text())
    if params["policy"] != asdict(policy) or params["network"] != n.meta["revision"]:
        raise ValueError("Produce matching arms before exporting the reference tables")
    inputs = json.loads((matched / "boundary.json").read_text())["fed"]["inputs"]
    if a.solver.genome is not None:
        protein_table(out, a, inputs)
    terminal = terminal_paths(matched / "path_pmol.csv")
    reactions = list(catalogue(n, a.enzymes, terminal))
    write_csv(out / "reactions.csv", reactions)
    write_csv(out / "path_endpoints.csv", transfers(n, terminal))
    write_csv(out / "capacities.csv", capacities(a, inputs))
    write_csv(out / "cohorts.csv", cohort_table(a))
    write_csv(out / "site_owners.csv", site_owners(a))
    totals = {k: np.abs(n.paths) @ v for k, v in terminal.items()}
    active = np.max(np.array(list(totals.values())), axis=0)
    # Below 10^-6 pmol/well = about 602,000 molecules per whole well.
    counts = {k: int(np.sum(v > 1.0e-6)) for k, v in totals.items()}
    write_json(
        out / "coverage.json",
        dict(
            original_shape=n.meta["original_shape"],
            selected_shape=n.s.shape,
            active_above_1e6th_pmol=counts,
            union_active=int(np.sum(active > 1.0e-6)),
            selected_paths=int(np.sum(np.any(n.paths, axis=0))),
            groups=len(a.enzymes.groups),
            elements=n.elements,
            max_absolute_reaction_imbalance=np.max(abs(n.atoms @ n.s)),
            max_absolute_path_imbalance=np.max(abs(n.atoms @ n.net)),
            sign="Reaction flux follows source direction. Endpoint flux is formation minus depletion.",
            precision="Unrounded in memory. Reconstructed well totals here use serialized path amounts.",
            scope="Kinetic panel alone, including host boundaries, before sinks and polymerization. Full combined extents are in matched/full_reactions.csv and matched/full_coverage.json.",
        ),
    )
