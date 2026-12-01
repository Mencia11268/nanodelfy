"""Regresión del JavaScript de la página de resultados (job.html).

La fila CALIB_EXP_FP del resumen de clasificación llega con
frequency_pct vacío (''); un ''.toFixed(2) rompía el renderizado de la
tabla Y del gráfico de barras de clases. Este test ejecuta el script de
la página en un DOM simulado (node) con un JSON realista y comprueba que
no hay errores y que ambos gráficos se pintan.

Requiere node en el sistema; se omite si no está disponible.
"""
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
JOB_HTML = REPO / "src" / "nanodelfy" / "templates" / "job.html"

HARNESS = r"""
const fs = require('fs');
const jobJson = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));

function makeEl(id) {
  return {
    id, _html: '', style: {}, href: '', textContent: '', dataset: {},
    set innerHTML(v) { this._html = v; }, get innerHTML() { return this._html; },
    appendChild(c) { this._html += (c && c._html) || ''; },
    addEventListener: () => {},
  };
}
const elements = {};
global.document = {
  title: '',
  documentElement: { lang: '' },
  getElementById: (id) => (elements[id] = elements[id] || makeEl(id)),
  querySelector: () => makeEl('tbody'),
  querySelectorAll: () => [],
  createElement: () => makeEl('tr'),
  addEventListener: () => {},
};
global.localStorage = { getItem: () => null, setItem: () => {} };
global.location = { origin: 'http://test', pathname: '/job/x' };
global.fetch = async () => ({ ok: true, json: async () => jobJson });
const errores = [];
console.error = (...a) => errores.push(String(a[1] && a[1].message || a));

eval(fs.readFileSync(process.argv[3], 'utf8'));

setTimeout(() => {
  const g = id => (elements[id] || {})._html || '';
  const cls = g('chart-classes');
  const mic = g('chart-micro');
  const dj = g('deljunc-wrap');
  const iseq = g('indelseq-wrap');
  console.log('RESULT ' + JSON.stringify({
    errores,
    clases_svg: cls.includes('<svg'),
    clases_barras: (cls.match(/<rect/g) || []).length,
    clases_unedited: cls.includes('Unedited'),
    clases_micro: cls.includes('MICROINDEL'),
    clases_total: cls.includes('EDITED_TOTAL'),
    micro_svg: mic.includes('<svg'),
    deljunc_bloques: (dj.match(/aln-block/g) || []).length,
    deljunc_barra: (dj.match(/del-bar/g) || []).length,
    deljunc_del: (dj.match(/aln-d/g) || []).length,
    deljunc_ins: (dj.match(/aln-i/g) || []).length,
    indelseq_bloques: (iseq.match(/aln-block/g) || []).length,
    indelseq_del: (iseq.match(/aln-d/g) || []).length,
    indelseq_ins: (iseq.match(/aln-i/g) || []).length,
    indelseq_corte: (iseq.match(/aln-cut/g) || []).length,
  }));
  process.exit(0);
}, 300);
"""

JOB = {
    "status": "done",
    "error": None,
    "params": {},
    "result": {
        "classification": {
            "summary": [
                {"class": "WT", "description": "wild type", "reads": 50,
                 "frequency_pct": 50.0},
                {"class": "MICROINDEL",
                 "description": "Reads with microindels at a guide cut "
                               "(no large deletion or inversion)",
                 "reads": 10, "frequency_pct": 10.0},
                {"class": "EDITED_TOTAL",
                 "description": "Any edit (deletion + inversion + microindel)",
                 "reads": 20, "frequency_pct": 20.0},
                {"class": "CALIB_EXP_FP",
                 "description": "Expected false positives under H0",
                 "reads": 0.99, "frequency_pct": ""},
                {"class": "TOTAL", "description": "total", "reads": 100,
                 "frequency_pct": 100.0},
            ],
        },
        "microindels": {
            "summary": [
                {"site": "guide_1@2017", "with_microindel": 3,
                 "pct_microindel_of_evaluable": "4.00"},
            ],
            "alleles_display": [
                {
                    "site": "guide_1@2017",
                    "cut_1based": "between 2017 and 2018",
                    "ref": "ACGTACGTACGTACGTACGT",
                    "cut_rel": 10,
                    "alleles": [
                        {"allele": "allele_001", "n_reads": 5, "pct": "6.25",
                         "events": "DEL3nt@ref2014",
                         "segments": [
                             {"t": "m", "seq": "ACGTACGTAC"},
                             {"t": "d", "seq": "GTA"},
                             {"t": "i", "seq": "TT"},
                             {"t": "m", "seq": "CGTACGTACGT"},
                         ]},
                    ],
                },
            ],
        },
        "deletion_view": {
            "ref_len": 3000,
            "expected": {"start": 999, "end": 2000},
            "cuts": [{"site": "guide_1@1005", "pos": 1005}],
            "deletions": [
                {"start": 1000, "end": 1999, "length": 999, "n": 40,
                 "pct": 40.0, "ins_total": 0, "from_guide": "guide_1@1005",
                 "to_guide": "", "label": "guide_1@1005",
                 "flank5": [
                     {"t": "m", "seq": "AAAACCCCGGGGTTTTAAAACCCC"},
                     {"t": "d", "seq": "GGGT"},
                     {"t": "i", "seq": "TTT"},
                     {"t": "m", "seq": "AA"}],
                 "flank3": [
                     {"t": "m", "seq": "TTTTGGGGCCCCAAAATTTTGGGGCCCCA"}],
                 "junction_insertion": "AC"},
            ],
        },
        "files": {},
    },
}


@pytest.mark.skipif(shutil.which("node") is None, reason="node no disponible")
def test_job_page_js_renderiza_graficos(tmp_path):
    html = JOB_HTML.read_text()
    scripts = re.findall(r"<script>(.*?)</script>", html, re.S)
    assert scripts, "job.html debe contener un script"
    script = tmp_path / "job.js"
    script.write_text(scripts[0])
    harness = tmp_path / "harness.js"
    harness.write_text(HARNESS)
    job_json = tmp_path / "job.json"
    job_json.write_text(json.dumps(JOB))
    out = subprocess.run(
        ["node", str(harness), str(job_json), str(script)],
        capture_output=True, text=True, timeout=60, check=True,
    )
    result = json.loads(
        [l for l in out.stdout.splitlines() if l.startswith("RESULT ")][0][7:]
    )
    assert result["errores"] == [], f"errores JS: {result['errores']}"
    assert result["clases_svg"], "el gráfico de clases debe pintarse"
    assert result["clases_barras"] >= 2, "deben pintarse barras (WT + CALIB)"
    # WT se muestra como "Unedited"; MICROINDEL y EDITED_TOTAL se pintan
    assert result["clases_unedited"], "WT debe mostrarse como Unedited"
    assert result["clases_micro"], "la fila MICROINDEL debe pintarse"
    assert result["clases_total"], "la fila EDITED_TOTAL debe pintarse"
    assert result["micro_svg"], "el gráfico de microindels debe pintarse"
    # secuencia de la unión de deleciones recurrentes
    assert result["deljunc_bloques"] == 1, "debe haber 1 bloque de unión"
    assert result["deljunc_barra"] == 1, "debe pintarse la barra de la deleción"
    assert result["deljunc_del"] >= 1, \
        "la deleción del flanco debe ir en rojo tachado"
    assert result["deljunc_ins"] >= 2, \
        "las inserciones (unión y flanco) deben ir en azul"
    # alineamiento de indels recurrentes por guía
    assert result["indelseq_bloques"] == 1, "debe haber 1 bloque de guía"
    assert result["indelseq_del"] >= 1, "la deleción debe ir en rojo"
    assert result["indelseq_ins"] >= 1, "la inserción debe ir en azul"
    assert result["indelseq_corte"] == 1, "el corte debe resaltarse"
