from ctypes import *
import os
os.environ['EGL_PLATFORM']='surfaceless'
e=CDLL('libEGL.so.1'); g=CDLL('libGLESv2.so.2')
P=c_void_p
e.eglGetDisplay.restype=e.eglCreateContext.restype=P
d=P(e.eglGetDisplay(0));assert e.eglInitialize(d,None,None)
a=(c_int*5)(0x3033,1,0x3040,64,0x3038);c=P();n=c_int()
assert e.eglChooseConfig(d,a,byref(c),1,byref(n)) and n.value
ctx=P(e.eglCreateContext(d,c,None,(c_int*3)(0x3098,3,0x3038)))
assert e.eglMakeCurrent(d,None,None,ctx)
def check(k,kind,flag):
 n=c_int();getattr(g,'glGet'+kind+'iv')(k,flag,byref(n))
 b=create_string_buffer(4096);getattr(g,'glGet'+kind+'InfoLog')(k,4096,None,b)
 assert n.value,b.value
for i in [0,2]:
 p=g.glCreateProgram()
 for j in [i,i+1]:
  sh=g.glCreateShader(35633-j%2);s=c_char_p(open('./shader61-'+str(j),'rb').read())
  g.glShaderSource(sh,1,byref(s),None);g.glCompileShader(sh);check(sh,'Shader',35713);g.glAttachShader(p,sh)
 g.glLinkProgram(p);check(p,'Program',35714);print('linked',i)
