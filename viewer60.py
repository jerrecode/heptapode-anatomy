from pathlib import Path
import json
p=Path(__file__).resolve().parent
h=(p/'versions/v59/viewer59.html').read_text()
js=(p/'replay.js').read_text().replace('RUNS',json.dumps(json.loads((p/'results60.json').read_text())['traces'],allow_nan=False))
assert h.count('</body>')==1 and 'id="panel"' in h
(p/'Heptapod-V60.html').write_text(h.replace('</body>','<script>'+js+'</script></body>'))
