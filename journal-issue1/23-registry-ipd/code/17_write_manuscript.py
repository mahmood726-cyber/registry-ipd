"""manuscript.md is a copy of code/body.md (the full text)."""
import os
H = os.path.dirname(os.path.abspath(__file__))
open(os.path.join(H, '..', 'manuscript.md'), 'w', encoding='utf-8', newline='\n').write(open(os.path.join(H, 'body.md'), encoding='utf-8').read())
