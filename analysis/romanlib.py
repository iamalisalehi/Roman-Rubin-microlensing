"""Shared reader for the Roman+Rubin forecast outputs.

Every analysis script goes through this module. The C++ side reports "not measured" as an explicit
-1.0 sentinel rather than NaN, and the sentinel rules are encoded once here.

Two rules:
1. A sentinel is never a measurement. -1.0 in any sigma, condition number or relative error means
   "could not be determined" and must never enter a sum, a mean, a ratio or a histogram.
2. Gate on okA/okB, never on flagi. `flagi` is set inside FisherM and is not reset per event, so it
   carries the previous characterised event's value on rows where nothing was characterised.
   `okA_J` and `okB_J` are reset every event.

Two indexing systems that look alike:
- `magb_*` / `blend_*` are per FILTER: u g r i z y are Rubin's, F146 is Roman's.
- `mbs0` / `fb0` are Rubin's r band; `mbs1` / `fb1` are Roman (F146). These are per TELESCOPE. The
  Fisher matrix fits a (fb, mbs) pair for every Rubin band with enough visits (r's is mbs0/fb0; the
  others are the sigfb_*/mbs_* columns) and Roman's F146 pair.
"""

from __future__ import annotations

import gzip
import io
import os
import re
import warnings

import numpy as np
import pandas as pd

from cparams import P            # the C++ headers' own numbers (analysis/cparams.py)

SENTINEL = -1.0

# Detection taxonomy -- see DetClass in include/fisher/fisher.h.
DET_CLASS = {
    0: "none",
    1: "joint-only",       # neither telescope alone would have found it
    2: "Rubin+joint",
    3: "Roman+joint",
    4: "both+joint",
    5: "ANOMALY",          # a telescope detected it but the joint test did not
}

# Characterisability taxonomy -- see SynergyClass in include/fisher/fisher.h.
SYN_CLASS = {
    0: "none",
    1: "both-alone",
    2: "Rubin-only",       # only Rubin characterises alone; Roman still sharpens the joint fit
    3: "Roman-only",
    4: "joint-only",       # NEITHER alone, but the joint fit works -- pure rescue
}

# Where t0 fell relative to Roman's observing seasons -- see T0Zone in include/surveys/schedule.h.
T0_ZONE = {
    0: "in-season",
    1: "in-gap",           # bracketed by Roman data: the gap-filling regime
    2: "off-mission",      # before Roman's first epoch or after its last: Rubin-only by construction
}

SURVEYS = {"joint": "J", "rubin": "L", "roman": "R"}

# Column layout of MapLMC2.dat, one row per aggregated sightline, in the order the `fil3 <<` block in
# src/sim/sightline.cpp writes them. Each of the first 22 quantities is a pair: [0] over all recorded
# events, [1] over detected events only.
_MAP_PAIRS = ["tE", "RE", "piE", "tetE", "Vt", "u0", "Ml", "opd", "Dl", "Ds", "vl",
              "vs", "mbs", "fb", "fwhm", "vsn", "DelT", "Struc", "murel", "Map",
              "nbl", "Ext"]
MAP_COLS = ([f"{n}_{i}" for n in _MAP_PAIRS for i in (0, 1)]
            + ["EffiD", "EffiL", "log10_EFF", "log10_Gamma", "log10_Neven",
               "Eru0", "ErtE", "Erfb", "ErpiE", "ErtetE", "Erml", "Erdl", "Ermul", "Ermus",
               "nsim", "numd0", "numd1", "nerr", "nri", "nde",
               "log10_Rostart", "log10_Nstart", "log10_nstart",
               # w_area is the deg^2 of sky this sightline stands for (constant unless
               # --stride-roman is used); lon/lat tie a map row to the events it produced.
               # Older files lack these three; load_sightlines() detects that by width.
               "w_area", "lon", "lat",
               # Median 5-sigma depth per LSST band (st.rubinDepthMed; -inf where the band has no
               # visit), which Rubin's acceptance in preselectEvent compares each draw's peak with.
               # Older files lack these six (NaN here).
               "depth5_u", "depth5_g", "depth5_r", "depth5_i", "depth5_z", "depth5_y"])
_N_DEPTH, _N_E1 = 6, 3


def _narrow(df, keep64):
    """float64 -> float32 and int64 -> int32, except the columns named in keep64."""
    out = {}
    for c in df.columns:
        if c in keep64:
            out[c] = df[c]
        elif df[c].dtype == np.float64:
            out[c] = df[c].astype(np.float32)
        elif df[c].dtype == np.int64:
            out[c] = df[c].astype(np.int32)
        else:
            out[c] = df[c]
    return pd.DataFrame(out, index=df.index)


def sightline_index(df):
    """(codes, keys): an int32 sightline code per row, and keys[code] = (lon, lat) to 3 dp.

    The keys are the rounded values of each sightline's first row, so dict lookups keyed on them
    (nsim, density_profile) match the (lon, lat) tuples used elsewhere, without a per-row tuple list.
    """
    lon = df["lon"].to_numpy(np.float64).round(3)
    lat = df["lat"].to_numpy(np.float64).round(3)
    # rint(x*1000) is the integer numpy's round(3) went through, so equal packs <=> equal pairs.
    packed = (np.rint(lon * 1000).astype(np.int64) + 1_000_000) * 10_000_000 \
        + (np.rint(lat * 1000).astype(np.int64) + 1_000_000)
    _, first, codes = np.unique(packed, return_index=True, return_inverse=True)
    keys = [(float(lon[i]), float(lat[i])) for i in first]
    return codes.astype(np.int32).ravel(), keys


def sightline_groups(codes):
    """Yield (code, row positions) per sightline, from sightline_index()'s codes."""
    order = np.argsort(codes, kind="stable")
    bounds = np.flatnonzero(np.diff(codes[order])) + 1
    for pos in np.split(order, bounds):
        if len(pos):
            yield int(codes[pos[0]]), pos


def resolve_table(path):
    """`path` if it exists, else its twin: plain, then `.colxz`, then `.gz` (whichever exists first).

    The twins are looked up under the base name, so `t.dat`, `t.dat.colxz` and `t.dat.gz` each find the others.
    """
    path = os.fspath(path)
    if os.path.exists(path):
        return path
    base = path
    for suffix in (".gz", ".colxz"):
        if base.endswith(suffix):
            base = base[:-len(suffix)]
    for cand in (base, base + ".colxz", base + ".gz"):
        if os.path.exists(cand):
            return cand
    return path


def open_text(path):
    """Open a text table for reading, gunzipping a `*.gz` name and decoding a `*.colxz` to row-major text.

    A `.colxz` is decoded WHOLE into memory here (about twice its plain size): small files only. The event
    reader streams the blocks instead, and `table_header` reads just the header.
    """
    path = os.fspath(path)
    if path.endswith(".colxz"):
        import coltable
        buf = io.BytesIO()
        coltable.decode(path, buf)
        return io.TextIOWrapper(io.BytesIO(buf.getvalue()))
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def _colxz_header(path):
    """The first `#` header line of a `.colxz` table (str, with its newline), or "" if it has none."""
    import coltable
    for blk in coltable.iter_blocks(path):
        return (blk.header_lines[0].decode() + "\n") if blk.header_lines else ""
    return ""


def table_header(path):
    """The column names of an event table (its first `#` line), for plain, `.gz` and `.colxz` names.

    A `.colxz` is not decoded: only its first block's header lines are read.
    """
    path = os.fspath(path)
    if path.endswith(".colxz"):
        line = _colxz_header(path)
    else:
        with open_text(path) as fh:
            line = fh.readline()
    return line.lstrip("#").split()


def _colxz_column(name, line):
    """One column line (space-joined tokens) -> Series, parsed by the same pd.read_csv call the plain
    table goes through (same engine, default float_precision), so values and dtype match bit for bit."""
    return pd.read_csv(io.BytesIO(line.replace(b" ", b"\n")), sep=r"\s+", comment="#", header=None,
                       names=[name])[name]


def _colxz_chunks(path, cols, usecols):
    """Yield one DataFrame per block of a `.colxz` table, holding only `usecols` (file order).

    Only the requested column lines of a block are parsed, so a few-column read costs a few
    columns' worth of memory; the other lines are skipped as bytes. A row-block (fallback) is parsed
    by pandas as the plain table would be.
    """
    import coltable
    keepset = None if usecols is None else set(usecols)
    want = [c for c in cols if keepset is None or c in keepset]
    idx = [cols.index(c) for c in want]
    header = None
    for blk in coltable.iter_blocks(path):
        if header is None:
            header = blk.header_lines
        elif blk.header_lines != header:
            raise ValueError(f"{path}: chunks have different headers")
        if not blk.nrows:
            continue
        if blk.columns is not None:
            if len(blk.columns) != len(cols):
                raise ValueError(f"{path}: block has {len(blk.columns)} columns, header names {len(cols)}")
            df = pd.DataFrame({c: _colxz_column(c, blk.columns[i]) for c, i in zip(want, idx)},
                              columns=want)
            if len(df) != blk.nrows:
                raise ValueError(f"{path}: a column block holds {len(df)} values per column, header says {blk.nrows}")
            yield df
        else:
            yield pd.read_csv(io.BytesIO(blk.raw_rows), sep=r"\s+", comment="#", header=None,
                              names=cols, usecols=want)


def _event_table_layout(path, usecols):
    path = resolve_table(path)
    colxz = path.endswith(".colxz")
    if colxz:
        header = _colxz_header(path)
    else:
        with open_text(path) as fh:
            header = fh.readline()
    if not header.startswith("#"):
        raise ValueError(
            f"{path}: no '#' header line. Files from older versions of the simulator have no header and a "
            f"different column set; they cannot be read with this loader."
        )
    cols = header.lstrip("#").split()

    reader_kw = dict(sep=r"\s+", comment="#", header=None, names=cols, compression="infer")
    if usecols is not None:
        missing = [c for c in usecols if c not in cols]
        if missing:
            raise ValueError(f"{path}: no such column(s) {missing}")
        reader_kw["usecols"] = list(usecols)
    return path, colxz, cols, reader_kw


def iter_events(path, usecols=None, chunksize=500_000):
    """Stream event frames in table order, with only the requested numeric columns."""
    path, colxz, cols, kwargs = _event_table_layout(path, usecols)
    if colxz:
        yield from _colxz_chunks(path, cols, kwargs.get("usecols"))
    else:
        with pd.read_csv(path, chunksize=chunksize, **kwargs) as frames:
            yield from frames


def load_events(path, keep=None, chunksize=None, usecols=None, narrow=False,
                keep64=("lon", "lat")):
    """Read the per-event table (test5.dat) written by the `filg_in <<` block.

    Column names come from the file's own `#` header, so a schema change surfaces as a loud mismatch.

    keep, chunksize -- read in chunks and keep only the rows `keep(chunk)` selects. The production
        table is millions of rows x ~90 float64 columns (~4 GB resident), enough to exhaust memory
        on a small machine; filtering per chunk holds the peak at one chunk plus the survivors.
        `keep` takes a chunk and returns a boolean mask over it, e.g.

            df = R.load_events(path, keep=lambda c: c["detJ"] == 1, chunksize=500_000)

        The default (keep=None) reads the whole file in one pass.

    usecols -- keep only these columns. For statistics over all draws, which cannot discard rows.
        The `detCls`/`synClass`/`t0zone` label columns are added only if their source column survives.

    On a `.colxz` table `chunksize` is ignored: `keep` and `narrow` see its 25,000-row blocks, so dtype
    narrowing is per block.

    narrow -- store floats as float32 and integers as int32, halving memory, for statistics that
        need every draw. float32 keeps 7 significant digits; callers must do arithmetic in float64.
        Columns in `keep64` stay float64 because they are matched, not computed with: lon/lat key
        the sightline lookup, and float64(float32(-0.319)) differs from the map file's -0.319.
    """
    path, colxz, cols, reader_kw = _event_table_layout(path, usecols)
    if colxz:
        # block by block (a block is <= 25,000 rows): keep/narrow act per block, which is what the chunked
        # plain read does too; chunksize is irrelevant, the blocks are the chunks.
        parts = []
        for chunk in _colxz_chunks(path, cols, reader_kw.get("usecols")):
            if keep is not None:
                chunk = chunk[keep(chunk)]
            if narrow:
                chunk = _narrow(chunk, keep64)
            parts.append(chunk)
        want = [c for c in cols if "usecols" not in reader_kw or c in reader_kw["usecols"]]
        if not parts:
            df = pd.DataFrame(columns=want)
        elif keep is None and not narrow:
            # concatenate column by column and build the frame once (never both the blocks and a full copy)
            out = {}
            for c in want:                      # each block's column is freed as its piece joins `out`
                out[c] = pd.concat([pt.pop(c) for pt in parts], ignore_index=True)
            df = pd.DataFrame(out, columns=want, copy=False)
        else:
            df = pd.concat(parts, ignore_index=True)
    elif keep is None and chunksize is None and not narrow:
        df = pd.read_csv(path, **reader_kw)
    else:
        parts = []
        with pd.read_csv(path, chunksize=chunksize or 500_000, **reader_kw) as it:
            for chunk in it:
                if keep is not None:
                    chunk = chunk[keep(chunk)]
                if narrow:
                    chunk = _narrow(chunk, keep64)
                parts.append(chunk)
        df = (pd.concat(parts, ignore_index=True) if parts
              else pd.DataFrame(columns=cols))

    expected = len(reader_kw.get("usecols", cols))
    if df.shape[1] != expected:
        raise ValueError(f"{path}: expected {expected} columns, data has {df.shape[1]}")

    for src, dst, mapping in (("detCls", "detClsName", DET_CLASS),
                              ("synClass", "synClassName", SYN_CLASS),
                              ("t0zone", "t0zoneName", T0_ZONE)):
        if src in df.columns:
            df[dst] = df[src].map(mapping)
    return df


def load_sightlines(path):
    """Read MapLMC2.dat, one row per aggregated sightline.

    The simulator opens this file in append mode, so a re-run without clearing it concatenates two
    runs (`nri`/`nde` restarting from zero part-way down is the signature).

    Malformed lines are dropped with a warning rather than killing the read. The stream is never
    flushed, so a killed run loses its buffered tail and the next run's first row lands on the
    fragment, leaving one line of the wrong width.
    """
    with open(path) as fh:
        lines = fh.readlines()
    widths = {}
    for i, line in enumerate(lines, start=1):
        if line.strip():
            widths.setdefault(len(line.split()), []).append(i)
    if len(widths) > 1:
        expected = max(widths, key=lambda w: len(widths[w]))
        bad = sorted(i for w, ii in widths.items() if w != expected for i in ii)
        warnings.warn(
            f"{path}: dropping {len(bad)} malformed line(s) (line numbers {bad[:5]}"
            f"{'...' if len(bad) > 5 else ''}); their sightlines are absent from the result. "
            f"A killed run loses this file's buffered tail.")
        kept = [ln for ln in lines if ln.strip() and len(ln.split()) == expected]
        path = io.StringIO("".join(kept))
        ncol = expected
    else:
        ncol = len(pd.read_csv(path, sep=r"\s+", header=None, nrows=1).columns)
    # Positional file with no header: the width identifies the vintage (no w_area/lon/lat; no
    # depths; current). Columns a file lacks come back NaN.
    full = len(MAP_COLS)
    if ncol not in (full - _N_DEPTH - _N_E1, full - _N_DEPTH, full):
        raise ValueError(f"{path}: {ncol} columns; expected {full - _N_DEPTH - _N_E1}, "
                         f"{full - _N_DEPTH} or {full}")
    df = pd.read_csv(path, sep=r"\s+", header=None, names=MAP_COLS[:ncol])
    for c in MAP_COLS[ncol:]:
        df[c] = np.nan
    return df


def load_provenance(path):
    """Parse run_provenance.txt into a dict of strings.

    The sightline-outcome block is appended at the end of a run, so its absence means the run
    did not finish.
    """
    prov = {}
    with open(path) as fh:
        for line in fh:
            m = re.match(r"^#\s+(\w+)\s+(.*?)\s*(?:#.*)?$", line)
            if m:
                prov[m.group(1)] = m.group(2).strip()
    return prov


# ---- Sentinel-aware accessors. Use these instead of touching the columns directly. ----

def sigma(df, param, survey, noise="W"):
    """1-sigma forecast for `param` from `survey`, NaN where it was not measured.

    param  : "tE" | "piE"    (photometric, gated on okA)
             "tetE"          (astrometric, gated on okB)
             "Ml"            (derived from tetE and piE, gated on its own positivity)
             "lnrho"         (the DATA-ONLY sigma of ln rho, the source radius in Einstein radii: what the survey's
                              photometry alone says, the prior P.RHO_PRIOR_SIGLN left out; gated on okA)
             "tetE_ph"       (FRACTIONAL error of the photometric thetaE = theta*/rho, sqrt(sigma_post(ln rho)^2 +
                              sigma(ln theta*)^2), the posterior sigma with the prior; gated on okA)
             "muL"           (FRACTIONAL error of the lens's heliocentric proper motion |mu_L|: astrometry gives
                              mus and thetaE, the light curve tE and the direction xi, with the parallax; columns
                              relMuL_<q>, gated on its own positivity, as "Ml")
             "vL"            (1-sigma error [km/s] of the lens's velocity on the sky, v_L = D_L mu_L, along its
                              worst-measured direction: sqrt of the largest eigenvalue of its 2x2 covariance; columns
                              sigVL_<q>. FRAME-INDEPENDENT, so it holds for the heliocentric or the Galactic-rest-frame
                              velocity alike. vLperp is the HELIOCENTRIC truth |v_L| = D_L |mu_L|; since sigVL is a
                              per-axis bound, sigVL / vLperp is only a heliocentric relative error)
             --source-model espl only (NaN under pspl). "lnrho" is written for every characterised partition (ln rho is a
             parameter of all of them, with a Gaussian prior of width P.RHO_PRIOR_SIGLN); NaN where the data hold no
             information on it. "tetE_ph" exists only where rho is MEASURED, the data-only sigma(ln rho) <=
             P.SIGLNRHO_MAX (see rho_measured); elsewhere thetaE comes from astrometry alone.
    survey : "joint" | "rubin" | "roman"
    noise  : astrometric noise variant for "tetE" and "Ml": "W" white (the main
             columns), "N" nominal, "P" pessimistic (columns sigtetE_N<q>, relMl_P<q>, gated on
             okB_N<q> ...). They exist for the joint and Roman partitions; Rubin's is the same
             in all three, so noise is ignored for "rubin". Photometric params ignore it.

    Gating is on the ok flag and on positivity: the flag can be set while an individual parameter
    is still a sentinel, because each partition fits its own active parameter subset
    (activePhotParams in include/fisher/fisher.h). E.g. an event Roman detects with no Rubin epochs
    has a valid joint fit in which the Rubin blend fraction was never free.
    """
    q = SURVEYS[survey]
    if noise not in ("W", "N", "P"):
        raise KeyError(f"unknown noise variant {noise!r}")
    v_ = "" if (noise == "W" or q == "L") else noise      # suffix: "", "N" or "P"
    if param in ("tE", "piE"):
        col, gate = f"sig{param}_{q}", f"okA_{q}"
    elif param == "tetE":
        col, gate = f"sigtetE_{v_}{q}", f"okB_{v_}{q}"
    elif param == "Ml":
        col, gate = f"relMl_{v_}{q}", None
    elif param == "muL":
        col, gate = f"relMuL_{q}", None
    elif param == "vL":
        col, gate = f"sigVL_{q}", None
    elif param == "lnrho":
        col, gate = f"siglnrho_{q}", f"okA_{q}"
    elif param == "tetE_ph":
        col, gate = f"rel_tetEph_{q}", f"okA_{q}"
    else:
        raise KeyError(f"unknown param {param!r}")

    v = df[col].astype(float)
    ok = (v > 0.0)
    if gate is not None:
        ok &= (df[gate] == 1)
    return v.where(ok)


def rho_measured(df, survey):
    """Boolean: did this survey's photometry MEASURE the source radius, so that the photometric thetaE = theta*/rho
    entered the event's thetaE, mass, distance and lens motion?

    True where the partition was characterised and the DATA-ONLY sigma(ln rho) (the siglnrho column, prior left out)
    is at most P.SIGLNRHO_MAX. ln rho is fitted in every partition of an espl run, with a Gaussian prior of width
    P.RHO_PRIOR_SIGLN, so a False here is not a missing fit but a source radius the data do not pin down: its
    uncertainty is then only marginalised over. A point-source run (--source-model pspl) has none.
    """
    q = SURVEYS[survey]
    s = df[f"siglnrho_{q}"].astype(float)
    return (df[f"okA_{q}"] == 1) & (s > 0.0) & (s <= P.SIGLNRHO_MAX)


def finite_source_dchi(df, survey):
    """dchiFS of the survey's partition, NaN where it was not computed (the -1 sentinel: a point-source run, an
    event never characterised, a telescope left out for too few epochs).

    dchiFS is the chi-squared by which the partition's epochs separate the uniform disc from a point source at
    the true parameters: a diagnostic of how strongly the disc is seen. It gates nothing (ln rho is fitted in every
    partition; rho counts as measured by sigma(ln rho), see rho_measured). Unlike rel_tetEph it is defined for
    events whose rho is not measured, so it is the variable to bin the finite-source effect in.
    """
    v = df[f"dchiFS_{SURVEYS[survey]}"].astype(float)
    return v.where(v >= 0.0)


def characterized(df, survey):
    """Abrams et al. 2025 characterization criterion: tE > 2*sigma_tE AND piE > 2*sigma_piE.

    Their criterion is used so Rubin-alone numbers are directly comparable to their published
    values; it is looser than sigma_tE/tE < 0.1 because two parameters are constrained at once.

    Returns a boolean Series; events where either sigma is unmeasured are False, never NaN.
    """
    s_tE = sigma(df, "tE", survey)
    s_piE = sigma(df, "piE", survey)
    return ((df["tE"] > 2.0 * s_tE) & (df["piE"] > 2.0 * s_piE)).fillna(False)


def ratio_joint_over(df, param, survey):
    """Per-event sigma_joint / sigma_<survey>, NaN unless BOTH were measured.

    Per event, then aggregate -- never a ratio of separately averaged sigmas. Adding data cannot
    worsen a Fisher forecast, so this is bounded above by 1 in exact arithmetic. A handful of events
    exceed 1 by ~1e-3, all with photometric condition number above 1e9, where double precision has
    lost most of its digits. A violation on a well-conditioned event would be a partitioning bug.
    """
    return sigma(df, param, "joint") / sigma(df, param, survey)


def detected(df, survey):
    """Boolean: did this survey's own detection test fire?"""
    return df[{"joint": "detJ", "rubin": "detL", "roman": "detR"}[survey]] == 1


def area_weight(df, prov=None):
    """Per-event sky-area weight in deg^2: the area of sky each row stands for.

    Sightlines inside Roman's footprint (~2.6% of the scanned region) are visited on a finer grid
    than those outside, so the sample is not proportional to sky area. Per-sightline quantities,
    statistics conditional on a selection (in-footprint events, per-field tables) and per-event
    ratios are unaffected. Anything pooled across the whole scan (survey-wide yield, histogram over
    all detections) must be weighted by this.

    Returns a float Series aligned to df. Falls back to the run's constant `area_per_sightline`
    for tables without a w_area column, and to 1.0 (plain counts) with no provenance.
    """
    if "w_area" in df.columns:
        return df["w_area"].astype(float)
    if prov and "area_per_sightline" in prov:
        return pd.Series(float(prov["area_per_sightline"]), index=df.index)
    return pd.Series(1.0, index=df.index)


def run_galaxy(sightlines, galaxy=None):
    """The galaxy model to weight a run with: `galaxy` if given, else read from its map table.

    See galaxy_model.GALAXIES. Runs made before the current model used older bar, disc or halo
    laws; the weight's star count and lens-distance normaliser must use the run's own galaxy.
    """
    import galaxy_model as G
    if galaxy is not None:
        return G.check_galaxy(galaxy)
    if sightlines is None or "lon" not in sightlines or "log10_Rostart" not in sightlines:
        raise ValueError("the event weight needs the run's galaxy model: pass the map table "
                         "(load_sightlines) or galaxy explicitly")
    galaxy = G.galaxy_for_map(sightlines)
    if galaxy != "current":
        print(f"  note: this run used the older galaxy model {galaxy!r} (see galaxy_model.GALAXIES); "
              f"weighting it with that model")
    return galaxy


def event_weight(df, sightlines, nsim_override=None, galaxy=None):
    """Per-event importance weight for a pooled statistic.

    A pooled fraction or median is a statement about the sky only if the events are distributed
    like real events. The simulator draws

        Dl  with density proportional to rho(Dl) sqrt(Ds x(1-x)),  x = Dl/Ds
        Ml  from the Kroupa IMF and remnant map (number-weighted)
        v   from the component Gaussians (unweighted)
        u0, t0 uniform

    while the event rate carries an extra factor `R_E * v_t`:

        Gamma = int dDl dM d^2v  n(Dl) phi(M) f(v) * 2 u0m * R_E(M, Dl) * v_t

    Dividing the rate by the sampling density leaves, per drawn event,

        W = [w_area * Nstart / nsim] * sqrt(Ml) * Vt * Z(Ds)

    The bracket converts one draw into sky events at that sightline (area, stars per deg^2, draws
    taken); `sqrt(Ml) * Vt` is the rate weighting the sampler omits; `Z(Ds)` is the normaliser of
    the lens-distance sampler (galaxy_model.lens_distance_norm). Constants common to all events
    (2 u0m, Tobs, the Einstein-radius coefficient, the mean lens mass) cancel in any weighted
    fraction, median or ratio and are omitted: this is not an absolute yield.

    Limitation: the exact source-star weight carries 1/<m> for the source's Galactic component, but
    the event table stores the lens's component only, so the draw-average `Nstart` is used. That is
    unbiased between sightlines and drops a within-sightline factor of at most ~1.5.

    Per-event quantities (sigma_joint/sigma_single, paired comparisons) are already weight-free;
    weight only when pooling across events. Quote the Kish effective sample size
    (sum w)^2 / sum(w^2) beside any weighted number.

    df          : event table from load_events()
    sightlines  : map table from load_sightlines(), for `nsim` and the (lon, lat) join
    nsim_override : optional {(lon, lat) rounded to 3 dp: nsim}, for sightlines missing from a
                    damaged map file. The run log prints `nsim` for every sightline.
    galaxy      : the run's galaxy model (a key of galaxy_model.GALAXIES); None reads it from `sightlines`
                  (galaxy_model.galaxy_for_map), so runs made with older models still weigh right.

    Returns a float Series aligned to df. Raises if any event's sightline has no `nsim`.
    """
    import galaxy_model as G

    if "w_area" not in df.columns:
        raise ValueError("event table has no w_area column (older simulator version), so no pooled weight")
    galaxy = run_galaxy(sightlines, galaxy)

    codes, keys = sightline_index(df)
    nsim = {}
    if sightlines is not None and "lon" in sightlines:
        for lon, lat, n in zip(sightlines["lon"], sightlines["lat"], sightlines["nsim"]):
            if np.isfinite(lon):
                nsim[(round(float(lon), 3), round(float(lat), 3))] = float(n)
    if nsim_override:
        nsim.update({(round(k[0], 3), round(k[1], 3)): float(v)
                     for k, v in nsim_override.items()})

    # Sightlines with no draw count have two causes:
    #   barren: a sightline that drew stars but ended with no characterised event skips both the
    #     map-row write and the `nsim:` print (src/sim/sightline.cpp). Its rows carry no detection
    #     and no characterisation, so weight 0 changes no weighted statistic or count.
    #   killed run: the map stream is unflushed, so an interrupted run loses its buffered tail and
    #     real sightlines go missing. Those rows carry detections; weighting them 0 would delete
    #     part of the sky.
    # So weight 0 only rows that demonstrably contribute nothing; raise otherwise.
    missing = sorted(k for k in keys if k not in nsim)
    zero_weight = np.zeros(len(df), dtype=bool)
    if missing:
        miss = set(missing)
        zero_weight = np.isin(codes, [c for c, k in enumerate(keys) if k in miss])
        countable = [c for c in ("detL", "detR", "detJ", "okA_J", "okB_J") if c in df.columns]
        if countable:
            carried = int((df.loc[zero_weight, countable] == 1).any(axis=1).sum())
        else:
            # No detection columns (a paired-satellite file, every row a detection): nothing
            # can be shown to be empty, so nothing may be dropped.
            carried = int(zero_weight.sum())
        if carried:
            raise ValueError(
                f"{len(missing)} sightline(s) in the event table have no nsim, e.g. "
                f"{missing[:3]}, and {carried:,} of their rows carry a detection or a "
                f"characterisation. That is the signature of a killed run whose map file lost "
                f"its buffered tail, NOT of barren sightlines; weighting them "
                f"at zero would delete part of the sky. Recover nsim from the run log and pass "
                f"nsim_override.")
        print(f"  note: {zero_weight.sum():,} rows from {len(missing)} barren sightline(s) "
              f"carry no detection and get weight 0 (they have no nsim to normalise by)")
        for k in missing:
            nsim[k] = 1.0      # placeholder; these rows are zeroed at the end regardless

    # One density profile per sightline, not per event.
    n_draws = np.empty(len(df))
    nstart = np.empty(len(df))
    Z = np.empty(len(df))
    Ds = df["Ds"].to_numpy()
    for c, pos in sightline_groups(codes):
        k = keys[c]
        prof = G.density_profile(*k, galaxy=galaxy)
        n_draws[pos] = nsim[k]
        nstart[pos] = prof.Nstart
        Z[pos] = G.lens_distance_norm(prof, Ds[pos])

    w = (df["w_area"].to_numpy() * nstart / n_draws
         * np.sqrt(df["Ml"].to_numpy()) * df["Vt"].to_numpy() * Z)
    # Barren rows are zeroed after the formula, the only place a weight becomes 0.
    w[zero_weight] = 0.0
    return pd.Series(w, index=df.index)


def keep_weightable(map_path=None, log_paths=()):
    """A `keep` predicate for load_events that drops rows no statistic can use.

    A barren sightline (drew stars, characterised nothing) writes its rows but no map row and no
    `nsim:` line, so those rows have no draw count, get weight 0 (see event_weight) and carry no
    detection. At the scan's western edge such a sightline runs to the full --maxdraws cap, so
    they can be most of the table; dropping them is a memory saving, not a cut.

    Returns None when there is nothing to filter against, so a caller can pass the result
    straight through to load_events(keep=...) unconditionally.
    """
    known = set()
    if map_path and os.path.exists(map_path):
        sl = load_sightlines(map_path)
        if "lon" in sl:
            known |= {(round(float(a), 3), round(float(b), 3))
                      for a, b in zip(sl["lon"], sl["lat"]) if np.isfinite(a)}
    known |= set(nsim_from_logs(log_paths).keys())
    if not known:
        return None

    def keep(chunk):
        k = zip(chunk["lon"].round(3), chunk["lat"].round(3))
        return pd.Series([p in known for p in k], index=chunk.index)

    return keep


def nsim_from_logs(paths):
    """{(lon, lat): nsim} from the run log's per-sightline report.

    The map file is written unflushed, so a killed run loses its buffered tail and the
    sightlines it finished last have no map row. The log still has them.
    """
    out, lon, lat = {}, None, None
    for p in paths or ():
        with open(p, errors="replace") as fh:
            for line in fh:
                m = re.match(r"^longtitude:\s*(\S+)\s+latitude:\s*(\S+)", line)
                if m:
                    lon, lat = round(float(m.group(1)), 3), round(float(m.group(2)), 3)
                elif line.startswith("nsim:") and lon is not None:
                    out[(lon, lat)] = float(line.split()[1])
    return out


# ---- Counting conventions ----
#
# A run keeps a drawn source either whenever its peak is visible ("every-star") or, with
# --blend-thinning (and in every run made before that option existed), with probability pKeep, the
# chance that one star of its blend is "realised" (Sajadian & Makler, criterion ii: "per-object").
# event_weight / yield_weight count draws as drawn, so they are the every-star weight of an
# every-star run and the per-object weight of a per-object run. count_weight converts to the other.
SELECTIONS = ("every-star", "per-object")
CONVENTIONS = SELECTIONS


def selection_mode(prov_path):
    """The run's source-selection mode, from the `source_selection` line of run_provenance.txt.

    A provenance file without the line is a run made before the option existed: "per-object".
    A missing file raises: the mode decides the weight, so it is never guessed.
    """
    if not os.path.exists(prov_path):
        raise FileNotFoundError(
            f"{prov_path}: no run_provenance.txt beside the map file, so the run's source-selection "
            f"mode is unknown. Pass the mode explicitly (attach_weight(..., mode=...)), or put the "
            f"run's provenance file next to the map; the script option --convention only chooses "
            f"the counting convention, not the run's mode.")
    mode = load_provenance(prov_path).get("source_selection", "per-object")
    if mode not in SELECTIONS:
        raise ValueError(f"{prov_path}: source_selection {mode!r}; expected one of {SELECTIONS}")
    return mode


def keep_probability(df, sightlines, mode, fixed_rubin_depths=False, hint=None):
    """Per-row probability that a per-object run keeps the draw (the table's pKeep column).

    Tables written by the current simulator have pKeep in both modes. Without it, a per-object run's
    value is rebuilt by acceptance_probability (agreeing to the table's 6 printed digits); an
    every-star table without pKeep cannot be rebuilt and raises. fixed_rubin_depths is the
    approximation of acceptance_probability for maps without per-sightline depths. `hint` is what
    the error tells the caller to do instead (default: pass --convention <the run's mode>).

    Two Rubin bands meet in a run, on purpose: pKeep and the legacy (per-object) selection stay on
    Rubin's r band (blend[2]) even if RUBIN_REF_BANDS is changed, while fb0, sigfb0_* and the dark-lens
    test's Rubin flux follow RUBIN_REF_BANDS.
    """
    hint = hint or f"or count as the run did: pass --convention {mode}"
    if "pKeep" in df.columns:
        return df["pKeep"].to_numpy(np.float64)
    if mode != "per-object":
        raise ValueError(
            "this every-star table has no pKeep column, so the per-object convention cannot be "
            f"rebuilt: load the table with pKeep (an older file has none), {hint}")
    need = ["u0", "lon", "lat"] + [f"{k}_{f}" for k in ("magb", "blend") for f in FILTERS]
    gone = [c for c in need if c not in df.columns]
    if gone:
        raise ValueError(f"the table has no pKeep and lacks {gone}, which the keep probability is "
                         f"rebuilt from: load them (an older file has no pKeep), {hint}")
    try:
        return acceptance_probability(df, sightlines, fixed_rubin_depths)
    except ValueError as e:
        raise ValueError(f"{e}. The keep probability is needed to count every star in a per-object "
                         f"run; {hint}") from e


def count_weight(w, p_keep, mode, convention, detected=None):
    """Weight w (event_weight or yield_weight, as the run drew it) in the requested convention.

    run mode      every-star    per-object
    every-star    w             w * p_keep
    per-object    w / p_keep    w
    The table holds every draw in both modes; the keep decision only changes which draws can be
    detected, so the convention acts on DETECTED rows: `detected` (boolean per row) selects them,
    and every other row keeps its native w (an undetected draw is the same draw in both
    conventions, so a denominator over all draws uses the native weight). A detected row with
    p_keep <= 0 cannot have been kept: it raises in the per-object -> every-star direction.
    Without `detected` every row is converted: pass a frame of detected rows only.
    """
    if mode not in SELECTIONS:
        raise ValueError(f"run mode {mode!r}; expected one of {SELECTIONS}")
    if convention not in CONVENTIONS:
        raise ValueError(f"convention {convention!r}; expected one of {CONVENTIONS}")
    w = np.asarray(w, dtype=np.float64)
    if convention == mode:
        return w.copy()
    p = np.asarray(p_keep, dtype=np.float64)
    sel = np.ones(w.shape, dtype=bool) if detected is None else np.asarray(detected, dtype=bool)
    if mode == "every-star":
        return np.where(sel, w * p, w)
    bad = sel & (w > 0) & ~(p > 0)
    if bad.any():
        raise ValueError(f"{int(bad.sum())} detected row(s) with weight > 0 have a keep probability "
                         f"of 0: 1/pKeep is undefined. Use the per-object convention, or re-run")
    return np.where(sel & (p > 0), w / np.where(p > 0, p, 1.0), w)


def add_convention_option(ap):
    """Add the --convention option every weighted script offers (default every-star)."""
    ap.add_argument("--convention", choices=CONVENTIONS, default="every-star",
                    help="how a source star is counted: every-star (each star whose peak is visible; "
                         "the default) or per-object (Sajadian & Makler criterion ii: with "
                         "probability equal to its blend fraction). Legacy runs give every-star "
                         "numbers by 1/pKeep, which needs the Rubin depths in the map file")
    return ap


def keep_columns(table_path, map_path, convention):
    """Extra event-table columns `attach_weight` needs when `usecols` restricts the load.

    None when the convention is the run's own; the pKeep column when the table has it; else the
    columns the per-object keep probability is rebuilt from.
    """
    mode = selection_mode(os.path.join(os.path.dirname(os.path.abspath(map_path)),
                                       "run_provenance.txt"))
    if convention == mode:
        return []
    header = table_header(resolve_table(table_path))
    if "pKeep" in header:
        return ["pKeep"]
    return [c for c in ["u0", "lon", "lat", "detL", "detR", "detJ"] + [f"{k}_{f}" for k in ("magb", "blend")
                                                        for f in FILTERS] if c in header]


def attach_weights(df, map_path=None, log_paths=(), unweighted=False, convention="every-star",
                   mode=None, hint=None):
    """Return (weights, native_weights, label) for a pooled statistic over `df`.

    The plumbing every figure script needs: read the sightline table, patch in `nsim` for
    sightlines a killed run's map file lost, and build the per-event weight.

    `convention` is how a source is counted: "every-star" (each star whose peak is visible; the
    headline) or "per-object" (Sajadian & Makler criterion ii: a star counts with probability equal
    to its blend fraction). `mode` is the run's own selection, read from the run_provenance.txt
    beside the map file unless given. See count_weight: `weights` is converted on detected rows
    (any of detL, detR, detJ equal to 1; with none of those columns every row is taken as
    detected) and native elsewhere. A fraction whose denominator includes undetected draws takes
    its numerator from `weights` over the detected rows and its denominator from `native_weights`
    over all rows (weighted_fraction(mask, weights, denominator=native_weights)).

    `unweighted=True` returns ones and says so in the label. A script must never fall back to
    unweighted silently: the unweighted sample over-represents long-tE events roughly tenfold.
    """
    if convention not in CONVENTIONS:
        raise ValueError(f"convention {convention!r}; expected one of {CONVENTIONS}")
    if unweighted:
        ones = pd.Series(1.0, index=df.index)
        return ones, ones, "unweighted"
    if not map_path:
        raise ValueError(
            "pooled statistics need the event-rate weight. Pass the map file "
            "(--map), adding --log for a run whose map file lost rows, or pass --unweighted "
            "to say deliberately that this figure is of the raw sample.")
    if mode is None:
        mode = selection_mode(os.path.join(os.path.dirname(os.path.abspath(map_path)),
                                           "run_provenance.txt"))
    sl = load_sightlines(map_path)
    native = event_weight(df, sl, nsim_override=nsim_from_logs(log_paths))
    w = native
    if convention != mode:
        cols = [c for c in ("detL", "detR", "detJ") if c in df.columns]
        det = (df[cols] == 1).any(axis=1).to_numpy() if cols else None
        w = pd.Series(count_weight(native.to_numpy(), keep_probability(df, sl, mode, hint=hint),
                                   mode, convention, detected=det), index=df.index)
    return w, native, f"event-rate weighted, {convention}, N_eff = {kish_neff(w):,.0f}"


def attach_weight(df, map_path=None, log_paths=(), unweighted=False, convention="every-star",
                  mode=None):
    """(weights, label) of attach_weights, for statistics over detected events only."""
    w, _, label = attach_weights(df, map_path, log_paths, unweighted, convention, mode)
    return w, label


# ---- Absolute yields ----
#
# event_weight() is the event rate with every factor common to all events stripped out, because a
# fraction does not need them. An absolute yield does:
#
#   one draw's rate per source star  gamma_i = (F / <M>) * 2 u0m * kappa * Z(Ds) * sqrt(M) * v_t
#   expected detected events         N = T * sum_k Omega_k Nstar_k / nsim_k * sum_i gamma_i det_i
#                                      = T * 2 u0m * kappa * F * sum_i W_i det_i / <M>
#
# with kappa = sqrt(4 G Msun / c^2) and the unit conversions that make Z (Msun/pc^3 kpc^1.5) times
# sqrt(M) times v_t (km/s) a rate. <M> is the mean lens mass of the population as drawn (the rate
# is per lens, and F rho / <M> is the lens number density), taken per Galactic component because
# the `bulge` population's mass function differs between them.
#
# u0m = 3.0 (u0 is drawn uniform on [0.001, u0m]) and t0 is uniform on [2 d, Tobs - 2 d], read from
# config/parameters.h.
U0M = P.u0m
T0_MARGIN_DAYS = P.T0_MARGIN_DAYS
_G, _C, _MSUN = 6.67430e-11, 2.99792458e8, 1.98847e30
_PC = 3.0856775814913673e16                           # m
_KPC = 1.0e3 * _PC
RATE_UNIT = (2.0 * U0M * np.sqrt(4.0 * _G * _MSUN / _C**2)   # m^0.5
             * _KPC**1.5 / _PC**3                            # Z's units -> m^-1.5
             * 1.0e3)                                        # v_t km/s -> m/s
# RATE_UNIT * Z * sqrt(M) * Vt / <M> is gamma_i in s^-1 per source star (F = 1).

# Per-filter single-visit depth and saturation (ugrizy, F146) from config/parameters.h `thre` / `satu`.
# Roman's F146 entries are what the C++ uses. For Rubin the C++ uses per-sightline medians of the
# matched visits' 5-sigma depths (st.rubinDepthMed) with saturation = depth - RUBIN_SATU_BELOW_M5;
# the map file carries them (depth5_*) and acceptance_probability reads them. The fixed ugrizy
# entries here are SRD-style values, used only with fixed_rubin_depths=True (an approximation).
THRE = P.thre
SATU = P.satu
FILTERS = ["u", "g", "r", "i", "z", "y", "F146"]


def draw_rate(df, sightlines=None, galaxy=None):
    """gamma_i: the rate (s^-1 per source star, F = 1) that draw i stands for.

    Independent of event_weight() (Z is recomputed here per sightline), so the optical-depth
    check in y1_absolute_yield.py tests the constants rather than re-deriving them.
    The run's galaxy model: `galaxy`, or read from its map table `sightlines` (run_galaxy).
    """
    import galaxy_model as G
    galaxy = run_galaxy(sightlines, galaxy)
    Z = np.empty(len(df))
    Ds = df["Ds"].to_numpy()
    codes, keys = sightline_index(df)
    for c, pos in sightline_groups(codes):
        Z[pos] = G.lens_distance_norm(G.density_profile(*keys[c], galaxy=galaxy), Ds[pos])
    return (RATE_UNIT * Z * np.sqrt(df["Ml"].to_numpy()) * df["Vt"].to_numpy()
            / mean_lens_mass(df))


def mean_lens_mass(df):
    """Per-row <M>: the mean of `Ml` over ALL draws of the same lens component (`struc`).

    Every draw is written to the table and the mass is drawn before any detection test, so a plain
    mean over rows is the sampler's own mean. Needs a table that still holds the undetected draws.
    """
    if not (df["detJ"] == 0).any():
        raise ValueError("mean_lens_mass needs the undetected draws too; this table has "
                         "only detections, whose masses are biased toward detectable ones")
    m = df.groupby("struc")["Ml"].transform("mean")
    return m.to_numpy()


def acceptance_probability(df, sightlines, fixed_rubin_depths=False):
    """P that the simulator kept this draw, rebuilt from the table (preselectEvent in src/sim/draw.cpp).

    A drawn star is kept for light-curve generation if Rubin could see its peak (Mpeak below the
    depth and baseline above saturation in >= 2 of ugrizy) AND a uniform draw falls below its r-band
    blend fraction, or likewise for Roman in F146. That thinning follows Sajadian & Makler
    (criterion ii): the blend fraction is the probability of "realising" one star of an unresolved
    blend, which counts events per resolved object. Both light curves are generated whenever either
    survey accepts, so detection is independent of which acceptance fired and 1/P undoes the
    thinning exactly.

    Rubin's depth is the sightline's median 5-sigma depth per band, from the map file's depth5_*
    columns (`sightlines` = load_sightlines()), matched to each row on (lon, lat) to 3 dp; saturation
    is that depth - RUBIN_SATU_BELOW_M5. A band with no visit has depth -inf and cannot be seen. A row
    whose sightline has no map row, or whose map has no depths (NaN), raises ValueError.
    fixed_rubin_depths=True instead uses the fixed THRE/SATU for Rubin, an approximation for runs
    whose map file has no depths; it can disagree with the C++ for any draw whose peak lies between
    the fixed and the per-sightline depth.
    """
    u0 = df["u0"].to_numpy()
    A0 = (u0**2 + 2.0) / np.sqrt(u0**2 * (u0**2 + 4.0))
    if fixed_rubin_depths:
        depth = np.broadcast_to(np.asarray(THRE[:6], dtype=float), (len(df), 6))
        satu = np.broadcast_to(np.asarray(SATU[:6], dtype=float), (len(df), 6))
    else:
        codes, keys = sightline_index(df)
        cols = [f"depth5_{f}" for f in FILTERS[:6]]
        table = {(round(a, 3), round(b, 3)): d for a, b, d in
                 zip(sightlines["lon"], sightlines["lat"], sightlines[cols].to_numpy())}
        missing = [k for k in keys if k not in table]
        if missing:
            raise ValueError(f"{len(missing)} sightline(s) of the table have no row in the map "
                             f"file (first: {missing[0]}); their Rubin depths are unknown")
        per_sl = np.array([table[k] for k in keys])
        if np.isnan(per_sl).any():
            raise ValueError("the map file has no per-sightline Rubin depths (an older "
                             "simulator version); rerun, or pass fixed_rubin_depths=True for the "
                             "approximate fixed-depth acceptance")
        depth = per_sl[codes]
        satu = depth - P.RUBIN_SATU_BELOW_M5
    seen = np.empty((len(df), 7), dtype=bool)
    for i, f in enumerate(FILTERS):
        mb, fb = df[f"magb_{f}"].to_numpy(), df[f"blend_{f}"].to_numpy()
        mpeak = mb - 2.5 * np.log10(A0 * fb + 1.0 - fb)
        if i < 6:
            seen[:, i] = (mpeak <= depth[:, i]) & (mb > satu[:, i])
        else:
            seen[:, i] = (mpeak <= THRE[i]) & (mb > SATU[i])
    pL = np.where(seen[:, :6].sum(axis=1) > 1, df["blend_r"].to_numpy(), 0.0)
    pR = np.where(seen[:, 6], df["blend_F146"].to_numpy(), 0.0)
    return 1.0 - (1.0 - pL) * (1.0 - pR)


def yield_weight(df, sightlines, tobs_days, nsim_override=None, galaxy=None):
    """Per-row expected number of events in the window, for F = 1.

    y_i = T * [w_area Nstar / nsim] * gamma_i. Summing y_i over detected rows gives the
    detected yield with every lens drawn from the population and F = 1; multiply by F.
    nsim counts every draw, so y_i is on every star in an every-star run and per resolved object in
    a per-object (legacy) run; count_weight(y, p_keep, mode, convention) converts to the other.
    galaxy: as in event_weight (None reads it from `sightlines`).
    """
    w = event_weight(df, sightlines, nsim_override=nsim_override, galaxy=galaxy).to_numpy()
    # event_weight = w_area Nstart/nsim sqrt(M) Vt Z; the rest of gamma is RATE_UNIT / <M>.
    T = (tobs_days - 2.0 * T0_MARGIN_DAYS) * 86400.0
    y = T * RATE_UNIT * w / mean_lens_mass(df)
    return y


def weighted_quantile(values, weights, q):
    """Quantile `q` of `values` under `weights`, by cumulative weight. NaN if empty."""
    v = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    ok = np.isfinite(v) & np.isfinite(w) & (w > 0)
    v, w = v[ok], w[ok]
    if v.size == 0:
        return np.nan
    o = np.argsort(v)
    c = np.cumsum(w[o]) / w[o].sum()
    return float(v[o][np.searchsorted(c, q)])


def weighted_median(values, weights):
    return weighted_quantile(values, weights, 0.5)


def weighted_fraction(mask, weights, denominator=None):
    """Weighted fraction of `mask` being true, over the whole weighted sample.

    `denominator` gives the weights the total is summed over when they differ from the numerator's
    (a count over detected draws as a fraction of all draws: attach_weights' native weights).
    """
    m = np.asarray(mask.fillna(False) if hasattr(mask, "fillna") else mask, dtype=bool)
    w = np.asarray(weights, dtype=float)
    tot = (w if denominator is None else np.asarray(denominator, dtype=float)).sum()
    return float(w[m].sum() / tot) if tot > 0 else np.nan


def kish_neff(w):
    """Effective sample size of a weighted sample: (sum w)^2 / sum(w^2).

    A weighted fraction over N events with a spread of weights carries the Poisson precision of
    this many unweighted ones. Report it whenever you report a weighted number.
    """
    w = np.asarray(w, dtype=float)
    return float(w.sum()**2 / np.square(w).sum()) if w.size else 0.0


# ---- Follow-up labels and the dark-lens probability ----
#
# Wyrzykowski & Mandel (2020, Sec. 2.1): all of an event's blend light is attributed to the lens, an
# upper limit on its light; if a main-sequence star of the lens's mass and distance would outshine
# the blend, the lens cannot be one. P(dark) is the fraction of posterior samples in which it would.
BLEND_CLEAN_FS = 0.6      # f_S at or above which a survey's source is "clean" (W&M's threshold)
DARK_P_MIN = 0.75         # "likely dark" when P(dark) exceeds this
BLEND_CLASSES = ("clean-both", "resolved-by-roman", "blended-roman-only", "blended-both",
                 "rubin-blended-no-roman", "clean-rubin-no-roman")


# i_AB - I_Vega for a typical reddened bulge giant; the CMD magnitudes are AB, OGLE's are Vega.
# Approximate (about 0.4 mag); the results depend on it weakly.
I_AB_MINUS_VEGA = 0.4


def blend_class(df):
    """Follow-up label of each event, from Rubin's f_S (fb0) and Roman's (fb1). Exhaustive and exclusive.

    Roman has data when ndw_R >= kMinTeleEpochs (the Fisher's own inclusion rule). Without Roman data
    the simulated fb1 is not a measurement, so it is not used: "rubin-blended-no-roman" (fb0 < 0.6)
    and "clean-rubin-no-roman" (fb0 >= 0.6). With Roman data, f_S at or above 0.6 called clean:
    "clean-both", "resolved-by-roman" (Rubin blended, Roman clean), "blended-roman-only" (Rubin
    clean, Roman blended), "blended-both".
    """
    fb0 = df["fb0"].to_numpy(float)
    fb1 = df["fb1"].to_numpy(float)
    if not np.isfinite(fb0).all() or not np.isfinite(fb1).all():
        raise ValueError("blend_class: fb0 or fb1 is not finite on some rows; select the rows with "
                         "a blend fraction first")
    c0 = fb0 >= BLEND_CLEAN_FS
    c1 = fb1 >= BLEND_CLEAN_FS
    has = df["ndw_R"].to_numpy(float) >= P.kMinTeleEpochs
    lab = np.select([~c0 & ~has, c0 & ~has, c0 & c1, ~c0 & c1, c0 & ~c1],
                    [BLEND_CLASSES[4], BLEND_CLASSES[5], BLEND_CLASSES[0], BLEND_CLASSES[1], BLEND_CLASSES[2]],
                    default=BLEND_CLASSES[3])
    return pd.Series(lab, index=df.index, name="blend_class")


def load_ms_hypothesis(path):
    """The main-sequence mass -> absolute AB magnitude table (CMD/lens_ml_table.py --hypothesis).

    Columns `comp` (Galactic component 0-3), `mass` [Msun] and `Mab_<band>` for u g r i z y F146, masses
    strictly increasing within each component. The older layout without `comp` (one relation for every
    component) still loads: it is returned with comp = -1 on every row. Raises on any other layout.
    """
    bands = [f"Mab_{b}" for b in FILTERS]
    a = np.loadtxt(path, comments="#", ndmin=2)
    if a.shape[1] == len(bands) + 2:
        t = pd.DataFrame(a, columns=["comp", "mass"] + bands)
        t["comp"] = t["comp"].astype(int)
        if not t["comp"].isin(range(4)).all():
            raise ValueError(f"{path}: comp must be 0-3")
    elif a.shape[1] == len(bands) + 1:
        t = pd.DataFrame(a, columns=["mass"] + bands)
        t.insert(0, "comp", -1)
    else:
        raise ValueError(f"{path}: {a.shape[1]} columns, expected {len(bands) + 2} (comp mass {' '.join(bands)}) "
                         f"or the older {len(bands) + 1} without comp")
    for c, g in t.groupby("comp"):
        if not (np.diff(g["mass"]) > 0).all():
            raise ValueError(f"{path}: masses are not strictly increasing (comp {c})")
    return t


def _ms_relation(ms, comp):
    """The rows of the table for Galactic component `comp` (all rows for an old-layout table)."""
    if (ms["comp"] == -1).all():
        return ms
    g = ms[ms["comp"] == comp]
    if g.empty:
        raise ValueError(f"the main-sequence table has no rows for component {comp}")
    return g


def _truncnorm01(mu, sg, u):
    """Inverse-CDF draw from N(mu, sg) truncated to [0, 1]; `u` uniform in [0, 1), shape of the result.

    Where sg is too small for the CDF to resolve (or the window carries no probability) the draw is
    mu clipped to [0, 1], the sg -> 0 limit.
    """
    from scipy.special import ndtr, ndtri
    mu, sg, u = np.broadcast_arrays(np.asarray(mu, float), np.asarray(sg, float), np.asarray(u, float))
    live = sg > 1e-12
    s = np.where(live, sg, 1.0)
    lo = ndtr((0.0 - mu) / s)
    hi = ndtr((1.0 - mu) / s)
    live &= (hi - lo) > 1e-12
    q = np.clip(lo + u * (hi - lo), 1e-300, 1.0 - 1e-16)
    x = np.where(live, mu + s * ndtri(q), mu)
    return np.clip(x, 0.0, 1.0)


def dark_lens_probability(df, partition, ms, n_samples=2000, seed=12345, ref_bands=None):
    """P(dark) per event: the fraction of posterior samples in which the blend cannot hide the lens.

    partition "joint" tests Rubin's reference band(s) (sigfb0_J > 0) and F146 (sigfb1_J > 0) with the
    joint mass error relMl_J; "rubin" the reference band(s) with sigfb0_L and relMl_L; "roman" F146
    with sigfb1_R and relMl_R. `ref_bands` are indices into FILTERS (default P.RUBIN_REF_BANDS);
    Rubin's baseline mbs0 and the lens flux are both summed over those bands together.

    Per sample: ln M ~ N(ln Ml, relMl); f_S ~ N(fb, sigfb) TRUNCATED to [0, 1] (the posterior under
    the physical prior; clipping would pile the mass of a poorly measured f_S on f_S = 1, zero blend
    light, and call every lens dark), independently per band (the joint fit's f_S correlation is
    not carried); a sigfb that is effectively zero gives f_S = fb; blend flux = 10^(-0.4 mbs) (1 - f_S); a
    main-sequence star of mass M at D_L has flux 10^(-0.4 (Mab(M) + 5 log10(D_L 100) + Alens)), Mab
    linear in ln M, the top row above the table, and a sample below the table's lowest mass is NOT
    excluded (a brown dwarf can hide anywhere). A sample is excluded when that flux exceeds the blend
    flux in ANY tested band.

    For "joint" and "rubin" Rubin's i and z are tested as well, each as a band of its own (its own f_S
    fb = blend_<band>, sigma sigfb_<band>_J / _L, baseline mbs_<band>, the lens's Alens_ / Mab_ in that
    band), whenever the table has the sigma column and it is > 0 and the band's other inputs are finite
    (otherwise the band is simply not tested). Their f_S draws come from generators of their own
    (seeded [seed, 3] for i, [seed, 4] for z), so the mass draws and the r / F146 draws are the same
    whatever i and z do, and adding a band can only raise P(dark). A table without those columns gives
    today's numbers exactly. D_L is held at its true value (an approximation: the forecast has no
    distance error, and the mass error is the dominant one); the mass centre is the true Ml.

    The relation is the event's own Galactic component's (column `struc`, 0 thin disc, 1 bulge, 2 thick
    disc, 3 halo; the lens's component for every population, remnants included); an old-layout table
    has one relation for all.

    Float in [0, 1]; NaN (no verdict) when relMl <= 0 (the -1 sentinel), no band is tested, or a
    tested band's inputs are not finite. Vectorised over events in chunks; deterministic for a seed.
    """
    spec = {"joint": ("relMl_J", "sigfb0_J", "sigfb1_J"), "rubin": ("relMl_L", "sigfb0_L", None),
            "roman": ("relMl_R", None, "sigfb1_R")}
    # Rubin's i and z: (band, sigma column) per partition; "roman" tests neither
    izcols = {"joint": (("i", "sigfb_i_J"), ("z", "sigfb_z_J")), "rubin": (("i", "sigfb_i_L"), ("z", "sigfb_z_L")),
              "roman": ()}
    if partition not in spec:
        raise ValueError(f"partition {partition!r}; expected one of {sorted(spec)}")
    relcol, s0col, s1col = spec[partition]
    rubin = list(P.RUBIN_REF_BANDS if ref_bands is None else ref_bands)
    col = lambda c: df[c].to_numpy(float)
    n = len(df)
    rel = col(relcol)
    lnM0 = np.log(col("Ml"))
    mu = 5.0 * np.log10(col("Dl") * 100.0)
    struc = col("struc")
    # per tested band: (fb, sigma, baseline mag, [(table column, lens-extinction column)], own generator or None)
    bands = []
    if s0col:
        bands.append((col("fb0"), col(s0col), col("mbs0"),
                      [(f"Mab_{FILTERS[b]}", f"Alens_{FILTERS[b]}") for b in rubin], None))
    if s1col:
        bands.append((col("fb1"), col(s1col), col("mbs1"), [("Mab_F146", "Alens_F146")], None))
    active = [b[1] > 0 for b in bands]
    ok = (rel > 0) & np.isfinite(rel) & np.isfinite(lnM0) & np.isfinite(mu)
    for (fb, sg, mbs, cols, _), act in zip(bands, active):
        good = np.isfinite(fb) & np.isfinite(sg) & np.isfinite(mbs)
        for _, ac in cols:
            good &= np.isfinite(col(ac))
        ok &= ~act | good
    n_old = len(active)
    # i and z: a row whose inputs are not finite leaves that band out (it never turns a verdict into NaN)
    for b, scol in izcols[partition]:
        if scol not in df.columns:
            continue
        fb, sg, mbs = col(f"blend_{b}"), col(scol), col(f"mbs_{b}")
        act = (sg > 0) & np.isfinite(fb) & np.isfinite(mbs) & np.isfinite(col(f"Alens_{b}"))
        bands.append((fb, sg, mbs, [(f"Mab_{b}", f"Alens_{b}")], np.random.default_rng([seed, 3 if b == "i" else 4])))
        active.append(act)
    ok &= np.isin(struc, (0, 1, 2, 3))
    rel_of = {c: _ms_relation(ms, c) for c in (0, 1, 2, 3) if (ms["comp"] == -1).all() or (ms["comp"] == c).any()}
    ok &= np.isin(struc, list(rel_of))
    lnm_of = {c: np.log(g["mass"].to_numpy(float)) for c, g in rel_of.items()}
    out = np.full(n, np.nan)
    # The rows today's function would test (a band of r / F146 active) keep today's mass and f_S draws, row for
    # row; the rows only i or z can test (r and F146 unfitted) are a second group with a generator of their own.
    ok_old = ok & np.any(active[:n_old], axis=0) if n_old else np.zeros(n, bool)
    ok_new = ok & np.any(active, axis=0) if active else np.zeros(n, bool)
    groups = [(np.flatnonzero(ok_old), np.random.default_rng(seed)),
              (np.flatnonzero(ok_new & ~ok_old), np.random.default_rng([seed, 5]))]
    chunk = max(1, 4_000_000 // n_samples)
    for idx, rng in groups:
        for lo in range(0, idx.size, chunk):
            i = idx[lo:lo + chunk]
            lnM = lnM0[i, None] + rel[i, None] * rng.standard_normal((i.size, n_samples))
            excl = np.zeros(lnM.shape, bool)
            for (fb, sg, mbs, cols, rg), act in zip(bands, active):
                t = act[i]
                if rg is not None:             # i / z: a stream of their own, drawn every chunk whatever the rows do
                    u = rg.random(lnM.shape)
                if not t.any():
                    continue
                fs = _truncnorm01(fb[i, None], np.where(t, sg[i], 0.0)[:, None],
                                  rng.random(lnM.shape) if rg is None else u)
                blend = 10.0 ** (-0.4 * mbs[i, None]) * (1.0 - fs)
                lens = 0.0
                low = np.zeros(lnM.shape, bool)
                for mc, ac in cols:
                    M = np.empty(lnM.shape)
                    for c, g in rel_of.items():       # each event's own component relation
                        r = np.flatnonzero(struc[i] == c)
                        if r.size:
                            M[r] = np.interp(lnM[r], lnm_of[c], g[mc].to_numpy(float))
                            low[r] = lnM[r] < lnm_of[c][0]
                    lens = lens + 10.0 ** (-0.4 * (M + mu[i, None] + col(ac)[i, None]))
                excl |= t[:, None] & ~low & (lens > blend)
            out[i] = excl.mean(axis=1)
    return pd.Series(out, index=df.index, name=f"pdark_{partition}")


def is_stratified(prov):
    """True if the run used --stride-roman, i.e. the sightlines stand for unequal sky areas.

    Scripts that quote an absolute yield from such a run must apply area_weight().
    """
    return bool(prov) and str(prov.get("stratified", "0")).strip() == "1"


def check_monotonicity(df, params=("tE", "piE", "tetE", "Ml"), tol=1e-9):
    """Assert sigma_joint <= sigma_single wherever both exist. Returns a list of violations.

    The joint Fisher matrix is the sum of the per-survey ones, so adding data cannot increase a
    forecast error; a violation indicates a partitioning bug.
    """
    bad = []
    for p in params:
        for s in ("rubin", "roman"):
            r = ratio_joint_over(df, p, s).dropna()
            if len(r) and r.max() > 1.0 + tol:
                bad.append((p, s, float(r.max()), int((r > 1.0 + tol).sum())))
    return bad


# Where the simulator writes run_provenance.txt, and where a copy is sometimes kept beside an
# archived run. Searched in order.
PROVENANCE_SEARCH = ("run_provenance.txt",
                     "files/MONTLMC/files/run_provenance.txt")


# Roman's per-exposure, per-coordinate astrometric error [mas], three models over the project's life.
# The run's run_provenance.txt says which one it used (roman_ast_model); use roman_ast_error_for_run.
#   "ksnr"      (2026-10-10 on; line "# astrometric_noise"): sqrt((k/SNR)^2 + floor^2), SNR from the
#               same exposure's F146 photometric error -- src/surveys/noise.cpp errRomanA.
#   "line_vega" (2026-10-02 to 2026-10-10; "# roman_noise ast: errRomanA(m_AB - ..."): a straight line in
#               log sigma between Lam et al. 2026's F146 Vega anchors, magnitudes converted AB -> Vega.
#   "line_ab"   (before 2026-10-02): the same line evaluated at the AB magnitude as if Vega.
# The line models' constants are a frozen record (they are no longer in config/parameters.h).
F146_AB_MINUS_VEGA = 1.0324
ROMAN_AST = dict(floor=1.1, mflr=20.62, mbkg=23.5, sbkg=10.0, slope_src=0.33285, slope_bkg=0.4)


def roman_ast_model(prov_path):
    """Which Roman astrometric error model the run that wrote `prov_path` used (see above)."""
    text = open(prov_path).read() if prov_path and os.path.exists(prov_path) else ""
    if "# astrometric_noise" in text:
        return "ksnr"
    if "# roman_noise" in text:
        return "line_vega"
    return "line_ab"


def roman_ast_vega_offset(prov_path):
    """AB - Vega offset a LINE-model run applied before errRomanA (0 if it did not convert)."""
    model = roman_ast_model(prov_path)
    if model == "ksnr":
        raise ValueError(f"{prov_path}: this run used the k/SNR astrometric model; "
                         "call roman_ast_error_for_run")
    return F146_AB_MINUS_VEGA if model == "line_vega" else 0.0


def roman_ast_error(mag_ab, ab_minus_vega=F146_AB_MINUS_VEGA):
    """The LINE model (runs before 2026-10-10), vectorised, at F146 AB [mas]."""
    a = ROMAN_AST
    m = np.asarray(mag_ab, dtype=float) - ab_minus_vega
    out = np.where(m > a["mbkg"], a["sbkg"] * 10.0 ** (a["slope_bkg"] * (m - a["mbkg"])),
                   np.where(m > a["mflr"], a["floor"] * 10.0 ** (a["slope_src"] * (m - a["mflr"])),
                            a["floor"]))
    return np.maximum(out, a["floor"])


_ROMAN_PHOT = None


def roman_phot_error(mag_ab):
    """errRomanM, vectorised: F146 per-exposure photometric error [mag], from files/sigma_roman.txt
    anchored to ROMAN_DEPTH5_AB exactly as src/run/inputs.cpp readRomanErrorTable does. Reads the
    table and constants of THIS checkout, so it describes a run only if neither changed since."""
    global _ROMAN_PHOT
    if _ROMAN_PHOT is None:
        t = np.loadtxt(os.path.join(P.root, "files", "sigma_roman.txt"))
        mag, err = t[:, 0].copy(), t[:, 1].copy()
        e5 = 1.0857 / 5.0
        i = int(np.argmax(err >= e5))
        if i == 0:
            raise ValueError("sigma_roman.txt never reaches 5 sigma")
        f = (np.log(e5) - np.log(err[i - 1])) / (np.log(err[i]) - np.log(err[i - 1]))
        mag += P.ROMAN_DEPTH5_AB - (mag[i - 1] + f * (mag[i] - mag[i - 1]))
        phot2 = np.maximum(err ** 2 - P.ROMAN_PHOT_FLOOR ** 2, 0.0)
        _ROMAN_PHOT = (mag, np.log(np.sqrt(phot2 + P.ROMAN_PHOT_FLOOR ** 2)))
    mag, logerr = _ROMAN_PHOT
    m = np.asarray(mag_ab, dtype=float)
    # log-linear interpolation; brighter than the table: its first value; fainter: the last segment
    slope = (logerr[-1] - logerr[-2]) / (mag[-1] - mag[-2])
    out = np.interp(m, mag, logerr)
    out = np.where(m > mag[-1], logerr[-1] + slope * (m - mag[-1]), out)
    return np.exp(out)


def roman_ast_error_ksnr(mag_ab):
    """errRomanA (2026-10-10 on), vectorised: sqrt((k/SNR)^2 + floor^2) at F146 AB [mas]."""
    err = roman_phot_error(mag_ab)
    rand = np.sqrt(np.maximum(err ** 2 - P.ROMAN_PHOT_FLOOR ** 2, 0.0))
    return np.hypot(P.ROMAN_AST_K * rand / 1.0857, P.ROMAN_AST_FLOOR)


def roman_ast_error_for_run(mag_ab, prov_path):
    """Roman's per-exposure astrometric error [mas] at F146 AB, by the model the run used."""
    model = roman_ast_model(prov_path)
    if model == "ksnr":
        return roman_ast_error_ksnr(mag_ab)
    return roman_ast_error(mag_ab, F146_AB_MINUS_VEGA if model == "line_vega" else 0.0)


def find_provenance(explicit=None, near=None):
    """Locate run_provenance.txt: an explicit path, then beside the events file, then the
    standard locations. Returns None if there is none -- callers must say so on the figure
    rather than print an unlabelled plot."""
    cands = []
    if explicit:
        cands.append(explicit)
    if near:
        cands.append(os.path.join(os.path.dirname(os.path.abspath(near)),
                                  "run_provenance.txt"))
    cands.extend(PROVENANCE_SEARCH)
    for c in cands:
        if c and os.path.exists(c):
            return c
    return None


def population(prov):
    """Which lens population produced a run, from its provenance.

    Provenance without a `population` line is the Kroupa-plus-remnants bulge population (the only
    one before the line was added), reported as "bulge (implied)".
    """
    if not prov:
        return "unknown"
    return prov.get("population", "bulge (implied)")


# What older runs' provenance did not say: the light-curve model of every run before the VBMicrolensing one.
LIGHTCURVE_LEGACY = ("legacy in-house point-source model: circular-orbit parallax tilted by a fixed angle, "
                     "heliocentric tE and xi")


def lightcurve_model(prov):
    """The light-curve model that produced a run, from its provenance (a dict from load_provenance).

    Runs from the VBMicrolensing model on carry a `lightcurve_model` line (geocentric parallax from the JPL
    ephemeris, Roman at L2 from its table, and the source: PSPL or ESPL, see source_model); the event table
    then also has the columns tEhel (the heliocentric Einstein time; tE is the geocentric one), piEN and
    piEE. Provenance without the line is a run of the legacy model, for which tE is the heliocentric time
    and the table has none of those columns.
    """
    if not prov:
        return "unknown"
    return prov.get("lightcurve_model", LIGHTCURVE_LEGACY)


def source_model(prov):
    """The source of the light-curve model that produced a run: "ESPL" (a uniform disc of the star's radius,
    finite-source point lens) or "PSPL" (a point), from the `lightcurve_model` line of its provenance.

    Every run before the finite source was added is a point-source run, so provenance without the line, or
    with a line that does not name ESPL, is "PSPL". "unknown" when there is no provenance at all.
    """
    if not prov:
        return "unknown"
    return "ESPL" if "ESPL" in prov.get("lightcurve_model", "") else "PSPL"


def has_geocentric_tE(prov):
    """True for a run whose tE and xi are geocentric (the VBMicrolensing model), False for a legacy run."""
    return bool(prov) and "lightcurve_model" in prov


def assert_same_population(provs, what="this figure"):
    """Refuse to pool runs from different lens populations.

    The event-rate weight carries a sqrt(Ml) factor that is only correct for the mass function
    actually sampled, so two populations in one pooled statistic give a wrong number.
    Comparing them side by side (one curve per population) is not pooling and does not come here.
    """
    names = {population(p) for p in provs if p}
    if len(names) > 1:
        raise ValueError(
            f"{what} mixes lens populations {sorted(names)}. Each population has its own mass "
            f"function, and the pooled weight is only valid for the one that was sampled. "
            f"Plot them as separate series instead of pooling them.")
    return names.pop() if names else "unknown"


def describe(path_events, path_prov=None):
    """One-line provenance summary to print at the top of every figure-producing script."""
    parts = [f"events={os.path.basename(path_events)}"]
    path_prov = find_provenance(path_prov, near=path_events)
    if path_prov and os.path.exists(path_prov):
        prov = load_provenance(path_prov)
        parts.append(f"population={population(prov)}")
        parts.append("lightcurve_model=" + ("vbm" if has_geocentric_tE(prov) else "legacy"))
        parts.append("source_model=" + source_model(prov))
        for k in ("git_commit", "stride", "events_target", "sightlines_aggregated"):
            if k in prov:
                parts.append(f"{k}={prov[k]}")
        if is_stratified(prov):
            # Loud: absolute yields from a stratified run are wrong by the oversampling factor
            # unless weighted.
            parts.append(f"STRATIFIED(stride_roman={prov.get('stride_roman', '?')};"
                         f" weight by w_area)")
        if "sightlines_aggregated" not in prov:
            parts.append("INCOMPLETE-RUN")
    else:
        parts.append("provenance=NOT FOUND")
    return "  ".join(parts)
