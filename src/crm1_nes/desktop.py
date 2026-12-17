"""Windows-friendly graphical setup; analysis runs in a normal CLI process."""
from pathlib import Path
import subprocess,sys,tkinter as tk
from tkinter import ttk,filedialog,messagebox
from datetime import datetime

def main():
    root=tk.Tk();root.title('CRM1-NES Finder & Scorer | RC1.4');root.geometry('730x380')
    root.columnconfigure(1,weight=1)
    mode=tk.StringVar(value='RC1.4');source=tk.StringVar();out=tk.StringVar();workers=tk.StringVar(value='4');confidence=tk.BooleanVar(value=False)
    def choose_source():
        val=filedialog.askdirectory(title='Choose AF3 model folder')
        if val:source.set(val)
    def choose_out():
        val=filedialog.asksaveasfilename(title='Save results workbook',defaultextension='.xlsx',filetypes=[('Excel workbook','*.xlsx')])
        if val:out.set(val)
    ttk.Label(root,text='CRM1-NES Finder & Scorer',font=('Segoe UI',18,'bold')).grid(row=0,column=0,columnspan=3,padx=14,pady=15,sticky='w')
    ttk.Label(root,text='Engine').grid(row=1,column=0,padx=12,pady=8,sticky='w');ttk.Combobox(root,textvariable=mode,values=['RC1.4'],state='readonly').grid(row=1,column=1,sticky='ew',padx=8)
    for row,label,var,command in [(2,'AF3 model folder',source,choose_source),(3,'Output workbook',out,choose_out)]:
        ttk.Label(root,text=label).grid(row=row,column=0,padx=12,pady=8,sticky='w');ttk.Entry(root,textvariable=var).grid(row=row,column=1,sticky='ew',padx=8);ttk.Button(root,text='Browse…',command=command).grid(row=row,column=2,padx=10)
    ttk.Label(root,text='CPU workers').grid(row=4,column=0,padx=12,pady=8,sticky='w');ttk.Entry(root,textvariable=workers).grid(row=4,column=1,padx=8,sticky='w')
    ttk.Checkbutton(root,text='I confirm cargo C-alpha B-factors encode actual 0–100 pLDDT.',variable=confidence).grid(row=5,column=0,columnspan=3,padx=12,pady=12,sticky='w')
    ttk.Label(root,text='Arbitrary PDB/mmCIF, chain selection and geometry-only inputs: use the CLI or Colab.').grid(row=6,column=0,columnspan=3,padx=12,sticky='w')
    def run():
        if not source.get() or not Path(source.get()).is_dir() or not confidence.get():messagebox.showerror('Missing input','Choose a folder and confirm pLDDT.');return
        try:n=int(workers.get());assert n>0
        except Exception:messagebox.showerror('Invalid workers','Enter a positive integer.');return
        target=Path(out.get()) if out.get() else Path(source.get())/f'NES_CRM1_{mode.get().split()[0].replace(".","_")}_{datetime.now():%Y%m%d_%H%M%S}.xlsx'
        if target.exists() and not messagebox.askyesno('Overwrite?',str(target)):return
        args=[sys.executable,'-m','crm1_nes.cli','analyze','--root-folder',source.get(),'--output',str(target),'--plots-dir',str(target.with_suffix(''))+'_plots','--workers',str(n),'--confirm-plddt']
        root.destroy();raise SystemExit(subprocess.call(args))
    ttk.Button(root,text='Run analysis',command=run).grid(row=7,column=1,pady=15,sticky='e')
    root.mainloop()
