import os
from subprocess import call

path = "Code\\Exercice2\\"
files = os.listdir(path)
files.remove("__pycache__")
files.remove("runallfrom2.py")

for n in files:
    call(["python", f"Code\\Exercice2\\{n}"])

