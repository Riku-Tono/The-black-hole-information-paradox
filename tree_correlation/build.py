"""Build a local Japanese HTML note, without a network dependency for equations."""
import subprocess,re,os
from pathlib import Path
from html.parser import HTMLParser
folder=Path(__file__).resolve().parent
css=(folder.parent/'haar_scaling'/'theme.css').read_text(encoding='utf8')
css=css.replace('QUANTUM INFORMATION     /     HAAR   •   01','QUANTUM INFORMATION     /     HAAR   •   04')
css+='\n#TOC ul{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));column-gap:1.5em;padding:.5em}#TOC ul ul{display:none}html{scroll-padding-top:2rem}h2,h3{scroll-margin:1rem}h4{color:#163044}#TOC a{line-height:1.55}math[display=block]{overflow-x:auto}p{overflow-wrap:break-word} h2:has(math){font-size:1.4rem}\n'
(folder/'theme.css').write_text(css,encoding='utf8')
raw=(folder/'tree_overlap_ja.md').read_text(encoding='utf8')
args=['pandoc','tree_overlap_ja.md','-f','markdown','-t','html5','--mathml','--standalone','--toc','--toc-depth=2','--embed-resources','--css=theme.css','-M','lang=ja','-M','title=最適測定木の重なりと残差の発散条件','--wrap=none']
p=subprocess.run(args,capture_output=True,cwd=folder,creationflags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0)
if p.stderr:print(p.stderr.decode('utf8'))
p.check_returncode()
s=p.stdout.decode('utf8')
class Extract(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links=[]
        self.ids=set()
        self.math=self.eq=self.headers=0
    def handle_starttag(self,t,a):
        attrs=dict(a)
        if t=='a':self.links.append(attrs['href'])
        if 'id' in attrs:self.ids.add(attrs['id'])
        if t=='math':
            self.math+=1
            self.eq+=int(attrs.get('display','')=='block')
        if t=='h2':self.headers+=1
f=Extract()
f.feed(s)
for url in f.links:
    if url.startswith('#'):assert url[1:] in f.ids,url
    elif not url.startswith('https://'):assert (folder/url).exists(),url
assert f.math>200 and f.eq==raw.count('$$')//2, (f.eq,raw.count('$$')//2)
assert '$' not in s and '<merror' not in s and '<script' not in s
print('HTML checks passed:',f.headers,'sections,',f.math,'math expressions,',f.eq,'display equations,',len(f.links),'links.')
(folder/'tree_overlap_ja.html').write_bytes(p.stdout)
