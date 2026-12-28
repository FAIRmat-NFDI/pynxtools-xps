# Data from SPECS instruments

The reader supports [SpecsLabProdigy](https://www.specs-group.com/nc/specs/products/detail/prodigy/) and SpecsLab 2 files from [SPECS GmbH](https://www.specs-group.com/specs/).
The parsers are in
[`src/pynxtools_xps/parsers/specs/`](https://github.com/FAIRmat-NFDI/pynxtools-xps/tree/main/src/pynxtools_xps/parsers/specs).

## Supported formats and versions

| Format | Extension | Software | Supported versions |
| ------ | --------- | -------- | ------------------ |
| SpecsLabProdigy binary | `.sle` | SpecsLabProdigy | see below |
| SpecsLab 2 XML | `.xml` | SpecsLab 2 | ≥ 4.63 (other versions likely work) |
| SpecsLabProdigy XY export | `.xy` | SpecsLabProdigy | any |

Supported `.sle` version ranges (derived from
[`SPECSSLEParser.supported_versions`](https://github.com/FAIRmat-NFDI/pynxtools-xps/blob/main/src/pynxtools_xps/parsers/specs/sle/parser.py)):

{{ parser_version_table("specs.sle.parser", "SPECSSLEParser") }}

If your file is rejected with a version error, check the SpecsLabProdigy version listed
in your SLE file against the ranges above.

## .sle data

Example data is available in the
[`examples/specs/sle/` directory](https://github.com/FAIRmat-NFDI/pynxtools-xps/tree/main/examples/specs/sle).

```console
pynx convert --params-file params.yaml
```

You can change how the SLE parser reads a file with two options. The option
`remove_align` is `true` by default, so the parser leaves out the alignment spectra that
were measured during the experiment. This can make the conversion of large files much
faster. The option `sum_channels` is `false` by default. If you set it to `true`, the
parser adds up the data of all detector channels into one spectrum.

You set these options in the `parser-options` section of the `params.yaml` file:

```yaml
dataconverter:
  parser-options:
    remove_align: true
```

On the command line, you give the same option with `--parser-option remove_align=true`.

## .xml data

Example data is available in the
[`examples/specs/xml/` directory](https://github.com/FAIRmat-NFDI/pynxtools-xps/tree/main/examples/specs/xml).

```console
pynx convert In-situ_PBTTT_XPS_SPECS.xml eln_data_xml.yaml --reader xps --nxdl NXxps --output In-situ_PBTTT.nxs
```

## .xy data

Example data is available in the
[`examples/specs/xy/` directory](https://github.com/FAIRmat-NFDI/pynxtools-xps/tree/main/examples/specs/xy).

```console
pynx convert MgFe2O4.xy eln_data_xy.yaml --reader xps --nxdl NXxps --output MgFe2O4.nxs
```

The XY parser has two options for files that are written in a slightly different way.
The option `commentprefix` is the text at the start of each comment line, `#` by default.
The option `n_headerlines` is the number of header lines in each data block, `14` by
default. You set them in the same way as the SLE options, in the `parser-options` section
of a params file or with `--parser-option <name>=<value>` on the command line.

## Further reading

- [Explanation > Parser architecture](../explanation/parser_architecture.md)
