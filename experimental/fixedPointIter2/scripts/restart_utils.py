import ast
import csv
import os
import re
import warnings

import numpy as np


_TIME_TOLERANCE = 1e-10
_POST_STEP_OUTPUT = re.compile(
    r"^(?:trans|psiXyl|seg_fluxes\d+(?:Cumul)?|Q_.+|root_segments_tips|"
    r"rhizoSegsId|rhizoCellId|hotspot_vol\d+|seg2cell_keys|seg2cell_vals|"
    r"root_radii|length_Segs|root_surf|organTypes|subTypes|id_orgs|ot_orgs|"
    r"st_orgs|lenOrg|parentNidx|nodes_[XYZ]|orgidPerNode|globalNodeId|"
    r"volOrg|nodeCTs)\.(?:txt|csv)$")

# files written by printData.printDiff1d3d at the BEGINNING of every outer time step
# (one row per step, no initial row; exud.csv has a header line)
_PRE_STEP_OUTPUT = re.compile(
    r"^(?:pHead|theta|watVol|exud|Soil_solute_conc\d+|scv_Soil_solute_conc\d+|"
    r"TotC_macro|WaterC_macro|content_diff1d3d(?:abs|rel)\d+|"
    r"sol_content(?:3d|1d)\d+)\.(?:txt|csv)$")


def read_restart_rows(file_path):
    rows = np.loadtxt(file_path, delimiter=",", ndmin=2)
    if rows.size == 0:
        raise ValueError(f"Restart file is empty: {file_path}")
    return rows


def restart_state_row(restart_dir, filename, legacy_filename, times,
                      time_index):
    aligned_path = os.path.join(restart_dir, filename)
    state_time_path = os.path.join(restart_dir, "restart_state_time.txt")
    if os.path.isfile(aligned_path) != os.path.isfile(state_time_path):
        raise ValueError(
            "Restart state files and restart_state_time.txt must be present "
            "together")
    if os.path.isfile(aligned_path):
        rows = read_restart_rows(aligned_path)
        state_times = read_restart_rows(state_time_path)[:, 0]
        if len(rows) != len(state_times):
            raise ValueError(
                f"{filename} has {len(rows)} rows, but "
                f"restart_state_time.txt has {len(state_times)}")
        matches = np.flatnonzero(np.isclose(
            state_times, times[time_index], rtol=0., atol=_TIME_TOLERANCE))
        if len(matches):
            return rows[int(matches[-1])]

    legacy_path = os.path.join(restart_dir, legacy_filename)
    rows = read_restart_rows(legacy_path)
    if len(rows) == len(times):
        return rows[time_index]

    if time_index == len(times) - 1:
        warnings.warn(
            f"{legacy_filename} has {len(rows)} rows, but time.txt has "
            f"{len(times)}. Using its last row for the latest restart time; "
            "this legacy snapshot may be from an earlier fixed-point iteration. "
            "Use aligned restart_*.csv snapshots for an exact restart.",
            RuntimeWarning,
        )
        return rows[-1]

    raise ValueError(
        f"{legacy_filename} has {len(rows)} rows, but time.txt has "
        f"{len(times)}. It has no time-aligned state for the selected "
        "restart time; an exact earlier restart requires aligned "
        "restart_*.csv snapshots.")


def resolve_restart_time(restart_dir, start_time=None):
    time_rows = read_restart_rows(os.path.join(restart_dir, "time.txt"))
    times = time_rows[:, 0]
    if not np.all(np.isfinite(times)) or np.any(np.diff(times) < 0):
        raise ValueError("time.txt contains invalid or unordered restart times")

    if start_time is None:
        time_index = len(times) - 1
    else:
        if not np.isfinite(start_time):
            raise ValueError("Restart time must be finite")
        matches = np.flatnonzero(
            np.isclose(times, start_time, rtol=0., atol=_TIME_TOLERANCE))
        if len(matches) == 0:
            raise ValueError(
                f"No saved checkpoint exists at time {start_time} in {restart_dir}")
        time_index = int(matches[-1])

    return float(times[time_index]), time_index, times



def _has_header(line):
    """ True if the first field of the line is not a number """
    first = line.split(",")[0].strip()
    try:
        float(first)
        return False
    except ValueError:
        return True


def _pre_step_keep_rows(restart_dir, times, time_index, default_keep):
    """ number of data rows to keep in the files written at the beginning of every outer time step.
        Normally: number of completed steps (default_keep). Older results can contain extra rows from
        repeated (retried) attempts of a step; then the row where the first attempt of the step after
        the restart state started is searched in pHead.csv (its content is the restart state), 
        and all rows before it are kept.
    """
    state_time_path = os.path.join(restart_dir, "restart_state_time.txt")
    aligned_path = os.path.join(restart_dir, "restart_pHead.csv")
    phead_path = os.path.join(restart_dir, "pHead.csv")
    if not (os.path.isfile(state_time_path) and os.path.isfile(aligned_path)
            and os.path.isfile(phead_path)):
        return default_keep
    try:
        rows = read_restart_rows(aligned_path)
        state_times = read_restart_rows(state_time_path)[:, 0]
        if len(rows) != len(state_times):
            return default_keep
        match = np.flatnonzero(np.isclose(
            state_times, times[time_index], rtol=0., atol=_TIME_TOLERANCE))
        if len(match) == 0:
            return default_keep
        state = rows[int(match[-1])]
        with open(phead_path, encoding="utf-8") as phead_file:
            phead_lines = phead_file.readlines()
        if len(phead_lines) <= default_keep:
            return default_keep
        hits = []
        for index in range(default_keep, len(phead_lines)):
            values = np.array(phead_lines[index].split(","), dtype=float)
            if values.shape == state.shape and np.allclose(
                    values, state, rtol=1e-9, atol=1e-9):
                hits.append(index)
        if not hits:
            return default_keep
        # first row of the block of identical rows that follows the completed steps
        keep = hits[0]
        if keep != default_keep:
            warnings.warn(
                f"pHead.csv has {keep - default_keep} extra rows before the restart point "
                "(repeated attempts of time steps); the output files of the soil state were "
                "aligned using the restart state.", RuntimeWarning)
        return keep
    except (ValueError, OSError):
        return default_keep


def restart_output_index(times, time_index):
    has_initial_duplicate = (
        len(times) > 1 and
        np.isclose(times[0], times[1], rtol=0., atol=_TIME_TOLERANCE))
    output_index = time_index - 1 if has_initial_duplicate else time_index
    if output_index < 0:
        raise ValueError(
            "The selected time.txt row has no corresponding completed output record")
    return output_index


def restart_root_segment_count(restart_dir, times, time_index):
    path = os.path.join(restart_dir, "length_Segs.txt")
    with open(path, newline="", encoding="utf-8") as root_file:
        rows = list(csv.reader(root_file))
    row_index = _root_geometry_row_index(rows, times, time_index, path)
    try:
        lengths = [float(value) for value in rows[row_index] if value.strip()]
    except ValueError as error:
        raise ValueError(
            f"Invalid root segment lengths in {path} at row {row_index + 1}"
        ) from error
    if not lengths or not np.all(np.isfinite(lengths)):
        raise ValueError(
            f"Invalid root segment lengths in {path} at row {row_index + 1}")
    return len(lengths)


def restore_restart_root_cell_mapping(restart_dir, times, time_index,
                                     root_system):
    keys_path = os.path.join(restart_dir, "seg2cell_keys.csv")
    values_path = os.path.join(restart_dir, "seg2cell_vals.csv")
    keys_exist = os.path.isfile(keys_path)
    values_exist = os.path.isfile(values_path)
    if not keys_exist and not values_exist:
        warnings.warn(
            "The checkpoint has no saved seg2cell mapping; root segment "
            "cell assignments cannot be validated.",
            RuntimeWarning,
        )
        return 0
    if keys_exist != values_exist:
        raise ValueError(
            "Checkpoint must contain both seg2cell_keys.csv and "
            "seg2cell_vals.csv")

    with open(keys_path, newline="", encoding="utf-8") as keys_file:
        key_rows = list(csv.reader(keys_file))
    with open(values_path, newline="", encoding="utf-8") as values_file:
        value_rows = list(csv.reader(values_file))
    row_index = _root_geometry_row_index(
        key_rows, times, time_index, keys_path)
    if row_index >= len(value_rows):
        raise ValueError(
            f"{values_path} has no row matching checkpoint row {row_index + 1}")
    try:
        key_row = key_rows[row_index]
        key_text = ",".join(key_row).strip()
        if key_text.startswith("{"):
            parsed_keys = ast.literal_eval(key_text)
            if not isinstance(parsed_keys, dict):
                raise ValueError("saved segment keys are not a dictionary")
            keys = [int(float(value)) for value in parsed_keys]
        else:
            keys = [int(float(value)) for value in key_row if value.strip()]
        values = [
            int(float(value)) for value in value_rows[row_index]
            if value.strip()
        ]
    except (SyntaxError, TypeError, ValueError) as error:
        raise ValueError(
            f"Invalid segment-to-cell mapping in {keys_path} or "
            f"{values_path} at row {row_index + 1}") from error
    if len(keys) != len(values) or len(set(keys)) != len(keys):
        raise ValueError(
            f"Invalid segment-to-cell mapping in {keys_path} and "
            f"{values_path} at row {row_index + 1}")

    saved_mapping = dict(zip(keys, values))
    current_mapping = {
        int(segment_id): int(cell_id)
        for segment_id, cell_id in root_system.seg2cell.items()
    }
    if saved_mapping.keys() != current_mapping.keys():
        missing = sorted(saved_mapping.keys() - current_mapping.keys())
        extra = sorted(current_mapping.keys() - saved_mapping.keys())
        raise ValueError(
            "Saved and replayed root mappings contain different segment IDs; "
            f"missing from replay: {missing[:10]}, extra in replay: {extra[:10]}")

    mismatches = [
        (segment_id, saved_mapping[segment_id], current_mapping[segment_id])
        for segment_id in sorted(saved_mapping)
        if saved_mapping[segment_id] != current_mapping[segment_id]
    ]

    cell_to_segments = {}
    for segment_id, cell_id in sorted(saved_mapping.items()):
        cell_to_segments.setdefault(cell_id, []).append(segment_id)
    root_system.seg2cell = saved_mapping
    root_system.cell2seg = cell_to_segments

    if (dict(root_system.seg2cell) != saved_mapping or
            {int(cell_id): list(segment_ids)
             for cell_id, segment_ids in root_system.cell2seg.items()}
            != cell_to_segments):
        raise RuntimeError("Could not restore the saved root-to-cell mapping")

    if mismatches:
        warnings.warn(
            f"Root replay changed segment-to-cell assignments for "
            f"{len(mismatches)} segments; restored the checkpoint mapping. "
            f"First mismatches (segment, saved cell, replayed cell): "
            f"{mismatches[:10]}",
            RuntimeWarning,
        )
    return len(mismatches)


def _root_geometry_row_index(rows, times, time_index, path):
    output_index = restart_output_index(times, time_index)
    if output_index < len(rows):
        return output_index
    raise ValueError(
        f"{path} has {len(rows)} rows, but time.txt has {len(times)}; "
        "cannot identify the saved root-geometry row")


def restart_cylinder_grids(restart_dir, times, time_index):
    root_radius_path = os.path.join(restart_dir, "root_radii.txt")
    with open(root_radius_path, newline="", encoding="utf-8") as root_file:
        root_radius_rows = list(csv.reader(root_file))
    output_index = _root_geometry_row_index(
        root_radius_rows, times, time_index, root_radius_path)
    root_radii = root_radius_rows[output_index]

    cylinder_dir = os.path.join(restart_dir, "cyl_val")
    grids = {}
    for filename in os.listdir(cylinder_dir):
        match = re.fullmatch(r"Cyl_time_(\d+)\.txt", filename)
        if match is None:
            continue
        segment_id = int(match.group(1))
        time_path = os.path.join(cylinder_dir, filename)
        cylinder_times = np.atleast_1d(
            np.loadtxt(time_path, delimiter=",")).reshape(-1)
        matches = np.flatnonzero(
            np.isclose(cylinder_times, times[time_index], rtol=0.,
                       atol=_TIME_TOLERANCE))
        if len(matches) == 0:
            continue
        if segment_id >= len(root_radii):
            raise ValueError(
                f"root_radii.txt has no radius for segment {segment_id} at "
                f"row {output_index + 1}")

        coord_path = os.path.join(cylinder_dir, f"Cyl_coord_{segment_id}.txt")
        coord_rows = read_restart_rows(coord_path)
        if len(coord_rows) != len(cylinder_times):
            raise ValueError(
                f"{coord_path} and its time file have different row counts")
        try:
            root_radius = float(root_radii[segment_id])
        except ValueError as error:
            raise ValueError(
                f"Invalid root radius for segment {segment_id} in "
                f"{root_radius_path}") from error
        if not np.isfinite(root_radius) or root_radius <= 0.:
            raise ValueError(
                f"Invalid root radius for segment {segment_id} in "
                f"{root_radius_path}")
        grids[segment_id] = (
            coord_rows[int(matches[-1])].copy(), root_radius)

    if not grids:
        raise ValueError(
            f"No saved cylinder grids at restart time {times[time_index]} "
            f"were found in {cylinder_dir}")
    return grids


def restart_cylinder_cell_count(restart_dir, restart_time):
    cylinder_dir = os.path.join(restart_dir, "cyl_val")
    time_files = sorted(
        filename for filename in os.listdir(cylinder_dir)
        if re.fullmatch(r"Cyl_time_\d+\.txt", filename)
    )
    if not time_files:
        raise FileNotFoundError(
            f"No saved cylinder time files found in {cylinder_dir}")

    cell_counts = set()
    matching_segments = 0
    for time_file in time_files:
        segment_id = re.fullmatch(r"Cyl_time_(\d+)\.txt", time_file).group(1)
        time_path = os.path.join(cylinder_dir, time_file)
        cylinder_times = np.atleast_1d(
            np.loadtxt(time_path, delimiter=",")).reshape(-1)
        matches = np.flatnonzero(
            np.isclose(cylinder_times, restart_time, rtol=0.,
                       atol=_TIME_TOLERANCE))
        if len(matches) == 0:
            continue

        volume_path = os.path.join(
            cylinder_dir, f"Cyl_cellVol_{segment_id}.txt")
        volume_rows = read_restart_rows(volume_path)
        if len(volume_rows) != len(cylinder_times):
            raise ValueError(
                f"{volume_path} and its time file have different row counts")
        cell_count = len(volume_rows[int(matches[-1])])
        if cell_count not in (9, 19):
            raise ValueError(
                f"Unsupported radial cell count {cell_count} for segment "
                f"{segment_id}; continuation supports 9 or 19")
        cell_counts.add(cell_count)
        matching_segments += 1

    if matching_segments == 0:
        raise ValueError(
            f"No saved cylinder state at restart time {restart_time} "
            f"was found in {cylinder_dir}")
    if len(cell_counts) != 1:
        raise ValueError(
            f"Cylinders saved at restart time {restart_time} use different "
            f"radial cell counts: {sorted(cell_counts)}")
    return cell_counts.pop()


def truncate_restart_output(restart_dir, times, time_index):
    keep_count = time_index + 1
    post_step_keep_count = restart_output_index(times, time_index) + 1
    time_count = len(times)

    root_updates = []
    state_removals = []
    state_time_path = os.path.join(restart_dir, "restart_state_time.txt")
    if os.path.isfile(state_time_path):
        state_times = read_restart_rows(state_time_path)[:, 0]
        if not np.all(np.isfinite(state_times)) or np.any(np.diff(state_times) < 0):
            raise ValueError("restart_state_time.txt contains invalid times")
        state_keep = np.flatnonzero(
            state_times <= times[time_index] + _TIME_TOLERANCE)
        state_keep_count = int(state_keep[-1]) + 1 if len(state_keep) else 0
        state_paths = [
            os.path.join(restart_dir, filename)
            for filename in os.listdir(restart_dir)
            if re.fullmatch(r"restart_(?:pHead|solution_\d+)\.csv", filename)
        ]
        if not state_paths:
            raise ValueError(
                "restart_state_time.txt exists without any restart state files")
        if state_keep_count == 0:
            state_removals.extend([state_time_path, *state_paths])
        else:
            for path in [state_time_path, *state_paths]:
                with open(path, encoding="utf-8") as state_file:
                    lines = state_file.readlines()
                if len(lines) != len(state_times):
                    raise ValueError(
                        f"{path} and restart_state_time.txt have different "
                        "row counts")
                if len(lines) > state_keep_count:
                    root_updates.append((path, lines[:state_keep_count]))

    pre_step_keep_rows = _pre_step_keep_rows(
        restart_dir, times, time_index, post_step_keep_count)
    for filename in os.listdir(restart_dir):
        path = os.path.join(restart_dir, filename)
        if not os.path.isfile(path) or not filename.endswith((".csv", ".txt")):
            continue
        if (filename == "restart_state_time.txt" or
                re.fullmatch(r"restart_(?:pHead|solution_\d+)\.csv", filename)):
            continue
        with open(path, encoding="utf-8") as output_file:
            lines = output_file.readlines()
        if _PRE_STEP_OUTPUT.fullmatch(filename):
            keep_lines = pre_step_keep_rows + (
                1 if (lines and _has_header(lines[0])) else 0)
            if len(lines) > keep_lines:
                root_updates.append((path, lines[:keep_lines]))
            continue
        if _POST_STEP_OUTPUT.fullmatch(filename):
            if len(lines) > post_step_keep_count:
                root_updates.append((path, lines[:post_step_keep_count]))
            continue
        if (time_count - 1 <= len(lines) <= time_count + 1
                and len(lines) >= keep_count):
            root_updates.append((path, lines[:keep_count]))

    cylinder_dir = os.path.join(restart_dir, "cyl_val")
    cylinder_updates = []
    cylinder_removals = []
    for filename in os.listdir(cylinder_dir):
        match = re.fullmatch(r"Cyl_time_(\d+)\.txt", filename)
        if match is None:
            continue

        segment_id = match.group(1)
        time_path = os.path.join(cylinder_dir, filename)
        try:
            cylinder_times = np.atleast_1d(np.loadtxt(
                time_path, delimiter=",")).reshape(-1)
        except FileNotFoundError as error:
            raise RuntimeError(
                f"Cylinder time file disappeared during restart truncation: "
                f"{time_path}. Check that only one continuation uses this "
                "results directory at a time.") from error
        keep_indexes = np.flatnonzero(
            cylinder_times <= times[time_index] + _TIME_TOLERANCE)
        segment_files = [
            os.path.join(cylinder_dir, item)
            for item in os.listdir(cylinder_dir)
            if re.fullmatch(rf"Cyl_(?!time_).+_{segment_id}\.txt", item)
        ]
        if len(keep_indexes) == 0:
            cylinder_removals.extend(segment_files)
            cylinder_removals.append(time_path)
            continue

        cylinder_keep_count = int(keep_indexes[-1]) + 1
        cylinder_paths = [time_path, *segment_files]
        for path in cylinder_paths:
            with open(path, encoding="utf-8") as cylinder_file:
                lines = cylinder_file.readlines()
            if len(lines) < cylinder_keep_count:
                raise ValueError(
                    f"{path} does not contain all rows through the restart time")
            cylinder_updates.append((path, lines[:cylinder_keep_count]))

    vtk_dir = os.path.join(restart_dir, "vtpvti")
    vtk_removals = []
    indexed_output = re.compile(r"^(?:plantAt|soil_rx|C\d+_)(\d+(?:\.\d+)?)$")
    day_output = re.compile(r".*day(\d+(?:\.\d+)?)$")
    for filename in os.listdir(vtk_dir):
        path = os.path.join(vtk_dir, filename)
        if not os.path.isfile(path):
            continue
        stem = os.path.splitext(filename)[0]
        match = indexed_output.fullmatch(stem)
        if match is not None:
            output_time = float(match.group(1)) / 10.
        else:
            match = day_output.fullmatch(stem)
            if match is None:
                continue
            output_time = float(match.group(1))
        if output_time > times[time_index] + _TIME_TOLERANCE:
            vtk_removals.append(path)

    for path, lines in root_updates + cylinder_updates:
        with open(path, "w", encoding="utf-8") as output_file:
            output_file.writelines(lines)
    for path in state_removals + cylinder_removals + vtk_removals:
        try:
            os.remove(path)
        except FileNotFoundError:
            pass
