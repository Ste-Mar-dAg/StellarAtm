import os
from subprocess import call

path = "Code\\Exercice5\\"
files = os.listdir(path)
files.remove("__pycache__")
files.remove("runallfrom5.py")

for n in files:
    call(["python", path + n])

