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
Tests that each XPS parser recognizes its own files and rejects all others.

pynxtools gives every input file to every parser of the reader and asks:
"Can you read this file?" These tests check the answers.
"""

import logging
from pathlib import Path

import pytest
from pynxtools.dataconverter.readers.parsers.probe import FileProbe
from pynxtools.dataconverter.readers.parsers.registry import (
    ParserRegistry,
    UnsupportedFileError,
)

from pynxtools_xps.parsers.phi.parser import PHIParser
from pynxtools_xps.parsers.scienta.igor_parser import (
    ScientaIgorParser,
    ScientaIgorParserOld,
    ScientaIgorParserPEAK,
)
from pynxtools_xps.parsers.scienta.txt_parser import ScientaTXTParser
from pynxtools_xps.parsers.specs.sle.parser import SPECSSLEParser
from pynxtools_xps.parsers.specs.xml.parser import SPECSXMLParser
from pynxtools_xps.parsers.specs.xy.parser import SPECSXYParser
from pynxtools_xps.parsers.vms.parser import VamasParser
from pynxtools_xps.parsers.vms_export.parser_export import VamasExportParser
from pynxtools_xps.parsers.vms_export.parser_results import VamasResultParser
from pynxtools_xps.reader import XPSReader

# The folder with the example files of all formats.
DATA_DIR = Path(__file__).parent / "data"

# Pairs of (parser, file) where the parser must say "yes, I can read it".
# Some formats have two files, e.g. PHI writes .spe and .pro files.
_POSITIVE_CASES = [
    pytest.param(VamasParser, "vms_regular/regular.vms", id="vamas-vms"),
    pytest.param(
        VamasExportParser, "vms_txt_export/vms_txt_export.txt", id="vamas-export-txt"
    ),
    pytest.param(
        VamasResultParser,
        "vms_analysis/FeO_analyzed_results.csv",
        id="vamas-result-csv",
    ),
    pytest.param(
        SPECSXMLParser, "specs_xml/In-situ_PBTTT_XPS_SPECS.xml", id="specs-xml"
    ),
    pytest.param(SPECSXYParser, "specs_xy/MgFe2O4_small.xy", id="specs-xy"),
    pytest.param(SPECSSLEParser, "specs_sle/EX439_S718_Au.sle", id="specs-sle"),
    pytest.param(PHIParser, "phi_spe/SnO2_10nm.spe", id="phi-spe"),
    pytest.param(PHIParser, "phi_pro/SnO2_10nm_1.pro", id="phi-pro"),
    pytest.param(ScientaTXTParser, "scienta_txt/Ag_0001.txt", id="scienta-txt"),
    pytest.param(
        ScientaIgorParserOld, "scienta_ibw/Ag_0001Ag__001.ibw", id="scienta-igor-old"
    ),
    pytest.param(
        ScientaIgorParser, "scienta_ibw/Ag_0001Ag__001.ibw", id="scienta-igor-wrapper"
    ),
    # ScientaIgorParserPEAK and ScientaHDF5Parser are missing here,
    # because there are no PEAK or HDF5 example files in tests/data/.
]

# Pairs of (parser, file) where the parser must say "no", because the file
# has another format. The hard cases are files with the same ending, e.g.
# the two kinds of .txt files (Scienta and CasaXPS export).
_NEGATIVE_CASES = [
    pytest.param(VamasParser, "specs_xy/MgFe2O4_small.xy", id="vamas-rejects-xy"),
    pytest.param(
        VamasParser,
        "vms_txt_export/vms_txt_export.txt",
        id="vamas-rejects-casa-xps-export",
    ),
    pytest.param(SPECSXMLParser, "vms_regular/regular.vms", id="specs-xml-rejects-vms"),
    pytest.param(
        SPECSXMLParser, "specs_xy/MgFe2O4_small.xy", id="specs-xml-rejects-xy"
    ),
    pytest.param(PHIParser, "vms_regular/regular.vms", id="phi-rejects-vms"),
    pytest.param(
        VamasExportParser,
        "scienta_txt/Ag_0001.txt",
        id="casa-xps-export-rejects-scienta-txt",
    ),
    pytest.param(
        VamasExportParser, "vms_regular/regular.vms", id="casa-xps-export-rejects-vms"
    ),
    pytest.param(
        ScientaTXTParser,
        "vms_txt_export/vms_txt_export.txt",
        id="scienta-txt-rejects-casa-xps-export",
    ),
    pytest.param(SPECSXYParser, "vms_regular/regular.vms", id="specs-xy-rejects-vms"),
    pytest.param(
        ScientaIgorParserOld,
        "vms_regular/regular.vms",
        id="scienta-igor-old-rejects-vms",
    ),
    pytest.param(
        ScientaIgorParserPEAK,
        "scienta_ibw/Ag_0001Ag__001.ibw",
        id="scienta-igor-peak-rejects-old-ibw",
    ),
]


@pytest.fixture
def pynx_caplog(caplog):
    """
    Catch the log messages of pynxtools in a test.

    The pynxtools logger does not pass its messages on to the root logger,
    so pytest's own caplog does not see them. This fixture connects them.
    """
    pynx_logger = logging.getLogger("pynxtools")
    pynx_logger.addHandler(caplog.handler)
    try:
        yield caplog
    finally:
        pynx_logger.removeHandler(caplog.handler)


@pytest.mark.parametrize("parser_cls, rel_path", _POSITIVE_CASES)
def test_matches_file_positive(parser_cls, rel_path):
    """
    Each parser must say "yes" to a file of its own format.

    A "yes" comes without a reason, because there is nothing to explain.
    """
    path = DATA_DIR / rel_path
    if not path.exists():
        pytest.skip(f"test file not found: {path}")
    # FileProbe holds what the parsers look at: the path, the file endings
    # and the first bytes of the file.
    result = parser_cls.match(FileProbe.from_path(path))
    assert result
    assert result.reason is None


@pytest.mark.parametrize("parser_cls, rel_path", _NEGATIVE_CASES)
def test_matches_file_negative(parser_cls, rel_path, pynx_caplog):
    """
    Each parser must say "no" to a file of another format.

    The "no" comes with a reason that names the parser, so a user can see
    which parser refused the file. Saying "no" must not log a warning:
    every parser checks every input file, so most answers are "no".
    """
    path = DATA_DIR / rel_path
    if not path.exists():
        pytest.skip(f"test file not found: {path}")
    with pynx_caplog.at_level("WARNING"):
        result = parser_cls.match(FileProbe.from_path(path))
    assert not result
    assert parser_cls.__name__ in result.reason
    # No warnings were logged.
    assert pynx_caplog.records == []


def test_reader_does_not_warn_on_extension_overlap(pynx_caplog):
    """
    Each .txt file must go to the right parser, without warnings.

    Scienta and the CasaXPS export both write .txt files, so both parsers
    check each .txt file. The registry of pynxtools must pick the parser
    that says "yes", and the "no" of the other parser must stay quiet.
    """
    scienta_txt = DATA_DIR / "scienta_txt/Ag_0001.txt"
    vamas_export_txt = DATA_DIR / "vms_txt_export/vms_txt_export.txt"
    for path in (scienta_txt, vamas_export_txt):
        if not path.exists():
            pytest.skip(f"test file not found: {path}")

    # The registry is what pynxtools uses to pick a parser for each file.
    registry = ParserRegistry(XPSReader.file_parsers)
    with pynx_caplog.at_level("WARNING"):
        assert registry.identify(scienta_txt) is ScientaTXTParser
        assert registry.identify(vamas_export_txt) is VamasExportParser

    assert pynx_caplog.records == []


def test_reader_reports_all_reasons_when_no_parser_matches(tmp_path):
    """
    A file that no parser can read must give an error with every reason.

    The error lists each parser with the reason why it said "no", so the
    user can see why the file was not read.
    """
    # A made-up file that is not in any XPS format.
    unmatched_file = tmp_path / "unmatched.foo"
    unmatched_file.write_bytes(b"not a real XPS file")

    with pytest.raises(UnsupportedFileError) as error:
        ParserRegistry(XPSReader.file_parsers).identify(unmatched_file)

    for parser_cls in XPSReader.file_parsers:
        assert parser_cls.__name__ in str(error.value)
