"""Build a single Japanese HTML document with native MathML via local Pandoc."""
from pathlib import Path
import subprocess
import re
here=Path(__file__).resolve().parent
main=(here/'analysis_ja.md').read_text(encoding='utf8').replace('](directions.md)','](#count)')
annex=(here/'directions.md').read_text(encoding='utf8')
annex=annex.replace('受信 3 量子ビットで最大ノルムを持つ復号方向の個数','付録　受信 3 量子ビットの最大方向数 {#count}',1)
command=['pandoc','-f','markdown+tex_math_single_backslash','-t','html5','--standalone','--mathml',
         '--toc','--toc-depth=2','--css=proof.css','--embed-resources','-M','lang=ja','-M',
         'title=QUANTUM INFORMATION　／　順位逆転の数理と検算','--wrap=none']
r=subprocess.run(command,input=(main+'\n\n'+annex).encode('utf8'),cwd=here,stdout=subprocess.PIPE,
                 stderr=subprocess.PIPE,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
if r.stderr: print(r.stderr.decode('utf8',errors='replace'))
r.check_returncode()
html=r.stdout.decode('utf-8')
assert html.count('<math ')>=100 and '<script' not in html
assert 'class="math display"' not in html or '<math display="block"' in html
bad=[a for a in re.findall(r'href="#([^"]+)"',html) if 'id="'+a+'"' not in html]
print('math blocks',html.count('<math '),'anchors not found',len(bad))
assert not bad,bad
(here/'proof.html').write_text(html,encoding='utf8')

