import os
from subprocess import call

path = "Code\\Exercice3\\"
files = os.listdir(path)
files.remove("__pycache__")
files.remove("runallfrom3.py")

for n in files:
    call(["python", path + n])

