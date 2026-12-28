# Copyright The NOMAD Authors.
#
# This file is part of NOMAD. See https://nomad-lab.eu for further info.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
"""
Base classes and typed intermediate representations for XPS parsers.
"""

import types
from dataclasses import dataclass
from typing import Any, ClassVar, Literal, Union, get_args, get_origin

import xarray as xr
from pynxtools.dataconverter.readers.parsers.file_parser import FileParser
from pynxtools.dataconverter.readers.parsers.parsed_data import ParsedData
from pynxtools.dataconverter.readers.parsers.probe import FileProbe

from pynxtools_xps.logging import _logger

VendorType = Literal["scienta", "specs", "phi", "various"]


@dataclass
class _XPSDataclass:
    """Base class for XPS dataclasses with runtime type enforcement and validation.

    Supports:
        - Plain types (int, float, str, ...)
        - PEP 604 unions (e.g. int | None)
        - typing.Union
        - list[T]
        - Any
    """

    def __setattr__(self, name: str, value: Any) -> None:
        """Intercept attribute assignment and enforce annotated types."""
        fields = getattr(self, "__dataclass_fields__", {})

        # Non-dataclass attributes → default behavior
        if name not in fields:
            super().__setattr__(name, value)
            return

        expected_type = fields[name].type
        coerced_value = self._coerce_value(value, expected_type, field_name=name)

        super().__setattr__(name, coerced_value)

    @classmethod
    def _coerce_value(
        cls,
        value: Any,
        expected_type: Any,
        *,
        field_name: str | None = None,
    ) -> Any:
        """Coerce a value to the expected type if possible.

        Args:
            value: The value being assigned.
            expected_type: The annotated type.
            field_name: Optional field name for error reporting.

        Returns:
            The validated or coerced value.

        Raises:
            TypeError: If coercion is not possible.
        """

        # Any always allowed
        if expected_type is Any:
            return value

        # Already valid → nothing to do
        if cls._is_instance_of_type(value, expected_type):
            return value

        origin = get_origin(expected_type)

        # Union / PEP 604
        if origin in (Union, types.UnionType):
            for arg in get_args(expected_type):
                if arg is type(None) and value is None:
                    return None

                # Try validation first
                if cls._is_instance_of_type(value, arg):
                    return value

                # Try coercion
                try:
                    return cls._coerce_value(value, arg)
                except TypeError:
                    continue

            raise TypeError(
                f"Cannot assign value {value!r} to field "
                f"{field_name!r}: expected {expected_type}"
            )

        # list[T]
        if origin is list:
            if not isinstance(value, list):
                raise TypeError(
                    f"Field {field_name!r} expects list, got {type(value).__name__}"
                )

            (inner_type,) = get_args(expected_type)
            return [
                cls._coerce_value(v, inner_type, field_name=field_name) for v in value
            ]

        # Plain type
        try:
            return expected_type(value)
        except Exception as exc:
            raise TypeError(
                f"Cannot assign value {value!r} to field "
                f"{field_name!r}: expected {expected_type}"
            ) from exc

    @classmethod
    def _is_instance_of_type(cls, value: Any, expected_type: Any) -> bool:
        """Check whether a value conforms to a possibly generic type."""

        if expected_type is Any:
            return True

        origin = get_origin(expected_type)

        # Union / PEP 604
        if origin in (Union, types.UnionType):
            return any(
                cls._is_instance_of_type(value, arg) for arg in get_args(expected_type)
            )

        # list[T]
        if origin is list:
            if not isinstance(value, list):
                return False
            (inner_type,) = get_args(expected_type)
            return all(cls._is_instance_of_type(v, inner_type) for v in value)

        # Plain type
        return isinstance(value, expected_type)

    def validate_types(self) -> bool:
        """Validate all dataclass fields against their type annotations.

        Returns:
            bool: True if all fields match their annotated types,
                  False otherwise.
        """
        valid = True

        for field_name, field_def in self.__dataclass_fields__.items():
            value = getattr(self, field_name)
            expected_type = field_def.type

            if not self._is_instance_of_type(value, expected_type):
                _logger.warning(
                    "Type mismatch in %s.%s: got %s, expected %s",
                    type(self).__name__,
                    field_name,
                    type(value).__name__,
                    expected_type,
                )
                valid = False

        return valid

    def __post_init__(self):
        if not self.validate_types():
            raise ValueError(f"Type mismatch in dataclass {type(self).__name__}")

    def dict(self):
        return self.__dict__.copy()


def _indent(text: str, n: int) -> str:
    """Prepend *n* spaces to every line of *text*."""
    prefix = " " * n
    return "\n".join(prefix + line for line in text.splitlines())


@dataclass
class ParsedSpectrum(ParsedData):
    """Typed intermediate representation for one XPS spectrum.

    Parsers return ``dict[str, ParsedSpectrum]`` where keys are NeXus entry
    names (e.g. ``"SampleName__Survey"``). The ``XPSReader`` accesses spectra
    directly through ``get_attr`` and ``get_data`` callbacks.

    Physical hierarchy::

        DETECTOR/raw_data              (cycle, scan, channel, *axes)
        PROCESS[channels_averaging]    (cycle, scan, *axes)   ← data field
        PROCESS[scan_averaging]        (cycle, *axes)          ← computed
        PROCESS[cycle_averaging]       (*axes,)                ← computed
        DATA[data]                     (*axes,) + errors       ← computed

    Channel averaging is parser-specific (detector geometry, MCD calibration)
    and must be performed by the parser before constructing this object.
    The remaining averaging steps are computed generically by the assembly layer.

    Attributes:
        data: Channel-averaged scan data, or ``None`` for metadata-only entries
            produced by ``_XPSMetadataParser`` subclasses.
            When not ``None``, required dims are ``("cycle", "scan")`` followed
            by one or more physical axes (typically ``"energy"``).
            Use ``n_cycles=1`` for formats without an explicit loop structure.
        raw:  Optional raw per-channel data.
            Required dims: ``("cycle", "scan", "channel")``, followed by the
            same physical axes as ``data``.
        metadata: Flat key-value metadata for ``@attrs:`` lookups in config
            files.  Keys should follow the same snake_case convention as the
            rest of the parser output.
    """

    # A ParsedData keeps its arrays in a dict. A spectrum keeps one
    # xarray.DataArray here instead, and the XPS reader reads it itself.
    data: xr.DataArray | None = None  # type: ignore[assignment]
    raw: xr.DataArray | None = None

    def __repr__(self) -> str:
        _BOOKKEEPING_DIMS = frozenset({"cycle", "scan", "channel"})

        def _da_summary(da: xr.DataArray | None, label: str) -> str:
            if da is None:
                return f"  {label:<6} None"
            dims_str = "(" + ", ".join(f"{d}={da.sizes[d]}" for d in da.dims) + ")"
            coord_parts = []
            for coord in da.coords:
                if coord in _BOOKKEEPING_DIMS:
                    continue
                vals = da.coords[coord].values
                unit = self.metadata.get(f"{coord}/@units", "")
                unit_str = f" {unit}" if unit else ""
                coord_parts.append(
                    f"{coord}=[{vals.min():.4g} \u2026 {vals.max():.4g}]{unit_str}"
                )
            coord_str = ("  " + "  ".join(coord_parts)) if coord_parts else ""
            return f"  {label:<6} {dims_str}{coord_str}"

        lines = ["ParsedSpectrum"]
        lines.append(_da_summary(self.data, "data:"))
        lines.append(_da_summary(self.raw, "raw:"))
        n = len(self.metadata)
        lines.append(f"  metadata ({n} keys):")
        for k, v in sorted(self.metadata.items()):
            v_str = str(v)
            if len(v_str) > 60:
                v_str = v_str[:57] + "..."
            lines.append(f"    {k:<50}  {v_str}")
        return "\n".join(lines)

    # ------------------------------------------------------------------
    # Computed aggregations (used by the reader's get_data)
    # ------------------------------------------------------------------

    def _require_data(self) -> xr.DataArray:
        """Return ``self.data``, raising if this is a metadata-only entry."""
        if self.data is None:
            raise ValueError(
                "This ParsedSpectrum is metadata-only (data=None). "
                "Aggregation methods are not available."
            )
        return self.data

    def average(self) -> xr.DataArray:
        """Mean across all cycles and scans. Shape: (*axes,)."""
        return self._require_data().mean(dim=["cycle", "scan"])

    def errors(self) -> xr.DataArray:
        """Std across all cycles and scans. Shape: (*axes,)."""
        return self._require_data().std(dim=["cycle", "scan"])

    def scan_average(self) -> xr.DataArray:
        """Mean across scans within each cycle. Shape: (cycle, *axes)."""
        return self._require_data().mean(dim="scan")

    def cycle_average(self) -> xr.DataArray:
        """Mean across cycles after scan averaging. Shape: (*axes,)."""
        return self.scan_average().mean(dim="cycle")

    def validate(self) -> None:
        """Check that required dimensions are present and shapes are consistent."""
        data = self._require_data()
        required = ("cycle", "scan")
        for dim in required:
            if dim not in data.dims:
                raise ValueError(
                    f"ParsedSpectrum.data must have a '{dim}' dimension; "
                    f"got dims: {tuple(data.dims)}"
                )

        if self.raw is not None:
            required_raw = ("cycle", "scan", "channel")
            for dim in required_raw:
                if dim not in self.raw.dims:
                    raise ValueError(
                        f"ParsedSpectrum.raw must have a '{dim}' dimension; "
                        f"got dims: {tuple(self.raw.dims)}"
                    )
            # Physical axes must match
            data_axes = [d for d in data.dims if d not in ("cycle", "scan")]
            raw_axes = [
                d for d in self.raw.dims if d not in ("cycle", "scan", "channel")
            ]
            if data_axes != raw_axes:
                raise ValueError(
                    f"ParsedSpectrum.data and .raw must share the same physical "
                    f"axes; data has {data_axes}, raw has {raw_axes}"
                )


class _XPSParser(FileParser):
    """Base class for all XPS file parsers.

    It is a core ``FileParser``: subclasses set ``supported_file_extensions``
    and implement the class method ``matches_file(probe)`` and
    ``_parse(probe)``. ``_parse`` fills ``self._data``, a
    ``dict[str, ParsedSpectrum]`` from NeXus entry names to spectra, and
    returns it.

    ``config_file`` names the config file in ``pynxtools_xps/config`` that
    is used for the files of this parser, unless the user gives one.
    """

    config_file: ClassVar[str] = ""
    _metadata_exclude_keys: ClassVar[frozenset[str]] = frozenset()

    def __repr__(self) -> str:
        lines = [f"{self.__class__.__name__}"]
        lines.append(f"Number of parsed entries: {len(self._data)}")
        lines.append("Entries:")
        for entry_name, spectrum in self._data.items():
            lines.append(f"    '{entry_name}':")
            lines.append(_indent(repr(spectrum), 8))
        return "\n".join(lines)

    def parse(self, probe: FileProbe, **options: Any) -> None:
        """Read the file, then write which file each spectrum came from.

        The metadata keys ``File`` and ``file_ext`` can be used in the config
        files, e.g. ``@attrs:File``.
        """
        super().parse(probe, **options)
        for spectrum in self._data.values():
            spectrum.metadata["File"] = str(probe.path)
            spectrum.metadata["file_ext"] = probe.path.suffix

    def _filter_metadata(self, raw: dict[str, Any]) -> dict[str, Any]:
        """Return *raw* with all ``_metadata_exclude_keys`` removed."""
        return {k: v for k, v in raw.items() if k not in self._metadata_exclude_keys}


class _XPSMetadataParser(_XPSParser):
    """
    Base class for parsers of files that only add metadata to the spectra
    of a main file, e.g. quantification exports.

    ``_parse()`` fills ``self._data`` with metadata-only entries:
    ``ParsedSpectrum(data=None, raw=None, metadata={...})``. Subclasses name
    the main parsers they work with in ``compatible_primary``, and set
    ``role = "metadata"``.

    ``add_metadata_to`` adds the metadata to the entries of the main file
    with the same name, or whose name ends with ``"__" + name``
    (see ``_matches_entry``).
    """

    def add_metadata_to(self, entries: dict[str, ParsedData]) -> None:
        """
        Add the metadata of each own entry to the first matching main entry.

        Args:
            entries: The entries of the main file, from NeXus entry name to
                ``ParsedSpectrum``.
        """
        for meta_entry, meta_spectrum in self._data.items():
            for main_entry, main_spectrum in entries.items():
                if self._matches_entry(meta_entry, main_entry):
                    main_spectrum.metadata.update(meta_spectrum.metadata)
                    break

    @staticmethod
    def _matches_entry(meta_key: str, main_key: str) -> bool:
        """Return True if *meta_key* aligns with *main_key*.

        Handles two cases:

        - **Exact match**: ``meta_key == main_key``
          (e.g. both are ``"FeO__Fe_2p"``).
        - **Suffix match**: ``main_key`` ends with ``"__" + meta_key``
          (e.g. ``meta_key="Fe_2p"``, ``main_key="FeO__Fe_2p"``), used when
          the metadata file has no sample identifier.
        """
        return main_key == meta_key or main_key.endswith("__" + meta_key)


def _align_name_part(name_part: str):
    """Make one part of the entry name compliant with NeXus standards."""
    translation_table = str.maketrans(
        {
            " ": "_",
            ",": "",
            ".": "_",
            "-": "_",
            ":": "_",
            "+": "_",
            "/": "_",
            "=": "",
        }
    )

    return name_part.translate(translation_table)


def _construct_data_key(spectrum: dict[str, Any]) -> str:
    """Construct a key for the ``data`` field of the xps_dict.

    Returns ``"cycle{N}_scan{M}"`` from ``loop_no`` and ``scan_no``
    fields in *spectrum*, defaulting to ``"cycle0_scan0"`` when absent.
    """
    loop_no = spectrum.get("loop_no")
    scan_no = spectrum.get("scan_no")
    cycle_key = f"cycle{loop_no}" if loop_no is not None else "cycle0"
    scan_key = f"scan{scan_no}" if scan_no is not None else "scan0"
    return f"{cycle_key}_{scan_key}"


def _construct_entry_name(parts: list[str]) -> str:
    """Construct name for the NXentry instances."""
    parts = [p for p in parts if p]
    if not parts:
        return ""
    if len(parts) == 1:
        return _align_name_part(parts[0])
    return "__".join([_align_name_part(part) for part in parts])
