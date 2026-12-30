"""Interfaz gráfica. Uso: python main.py"""
import json
import os
import queue
import random
import threading
import tkinter as tk
import webbrowser
from tkinter import filedialog, messagebox, ttk

from nucleo import completo, diploide, euler, io_fasta, visual
from nucleo.pipeline import ejecutar, tabla
from nucleo.simulador import MIN_GENOMA, Config


class App:
    def __init__(self, root):
        self.root = root
        root.title("Ensamblador con grafos de De Bruijn")
        root.geometry("980x700")
        root.minsize(860, 600)
        self.cola = queue.Queue()
        self.genoma, self.nombre = io_fasta.leer_fasta(io_fasta.FASTA_LOCAL)
        self.r1 = self.r2 = self.r3 = self.r4 = None
        self.ruta_dip = diploide.LEVADURA
        self.botones = []

        ent = ttk.LabelFrame(root, text="Secuencia de entrada", padding=8)
        ent.pack(fill="x", padx=10, pady=(10, 4))
        ttk.Label(ent, text="Accesión NCBI:").pack(side="left")
        self.acceso = tk.StringVar(value="L43967.1")
        ttk.Entry(ent, textvariable=self.acceso, width=14).pack(side="left", padx=4)
        ttk.Label(ent, text="Tu correo:").pack(side="left", padx=(8, 0))
        self.correo = tk.StringVar()
        ttk.Entry(ent, textvariable=self.correo, width=24).pack(side="left", padx=4)
        self._boton(ent, "Descargar", self.descargar)
        self._boton(ent, "Abrir FASTA", self.abrir)
        self.info = ttk.Label(root, padding=(12, 2))
        self.info.pack(fill="x")

        nb = ttk.Notebook(root)
        nb.pack(fill="x", padx=10, pady=4)
        p1, p2, p4, p3 = (ttk.Frame(nb, padding=10) for _ in range(4))
        nb.add(p1, text="1. Camino euleriano")
        nb.add(p2, text="2. Mini-Verkko2")
        nb.add(p4, text="3. Genoma completo con Hi-C")
        nb.add(p3, text="4. Bacterias")

        f = ttk.Frame(p1)
        f.pack(fill="x")
        ttk.Label(f, text="Fragmento (nt):").pack(side="left")
        self.largo = tk.StringVar(value="300")
        ttk.Entry(f, textvariable=self.largo, width=7).pack(side="left", padx=4)
        ttk.Label(f, text="Solapamiento (nt):").pack(side="left", padx=(8, 0))
        self.solape = tk.StringVar(value=str(euler.SOLAPE))
        ttk.Spinbox(f, from_=0, to=euler.LARGO - 1, textvariable=self.solape, width=4).pack(side="left", padx=4)
        ttk.Label(f, text="Error de lectura (%):").pack(side="left", padx=(8, 0))
        self.error = tk.StringVar(value="0")
        ttk.Entry(f, textvariable=self.error, width=5).pack(side="left", padx=4)
        ttk.Label(f, text="Copias:").pack(side="left", padx=(8, 0))
        self.copias = tk.StringVar(value="1")
        ttk.Entry(f, textvariable=self.copias, width=5).pack(side="left", padx=4)
        self._boton(f, "Ensamblar y comparar", self.parte1)
        f = ttk.Frame(p1)
        f.pack(fill="x", pady=(8, 0))
        self._boton(f, "Ver grafo", lambda: self.ver(1, visual.fig_grafo, "grafo"))
        self._boton(f, "Ver recorrido (texto)", self.recorrido_texto)
        self._boton(f, "Ver recorrido animado", lambda: self.ver(1, visual.fig_recorrido, "recorrido"))
        self._boton(f, "Límite: repeticiones", self.limite)
        self._boton(f, "Guardar FASTA", lambda: self.guardar(1))

        f = ttk.Frame(p2)
        f.pack(fill="x")
        self.param = {}
        for clave, txt, val in (("semilla", "Semilla:", "7"), ("pares_hic", "Pares Hi-C:", "40000"),
                                ("largo_ul", "Largo UL:", "6000"), ("cob_la", "Cobertura LA:", "25")):
            ttk.Label(f, text=txt).pack(side="left", padx=(6, 0))
            self.param[clave] = tk.StringVar(value=val)
            ttk.Entry(f, textvariable=self.param[clave], width=7).pack(side="left", padx=2)
        self._boton(f, "Ejecutar los 5 pasos", self.parte2)
        f = ttk.Frame(p2)
        f.pack(fill="x", pady=(8, 0))
        for txt, fig, nom in (("Grafo por etapas", visual.fig_etapas_grafo, "etapas"),
                              ("Faseo", visual.fig_faseo, "faseo"),
                              ("Contactos Hi-C", visual.fig_contactos, "contactos"),
                              ("Andamios", visual.fig_andamios, "andamios"),
                              ("Comparación", visual.fig_comparacion, "comparacion")):
            self._boton(f, txt, lambda fig=fig, nom=nom: self.ver(2, fig, nom))
        self._boton(f, "Guardar FASTA", lambda: self.guardar(2))
        self._boton(f, "Reporte completo", self.reporte)

        f = ttk.Frame(p4)
        f.pack(fill="x")
        ttk.Label(f, text="Cromosomas:").pack(side="left")
        self.cromos = tk.StringVar(value=", ".join(diploide.PREDETERMINADOS))
        ttk.Entry(f, textvariable=self.cromos, width=24).pack(side="left", padx=4)
        ttk.Label(f, text="Hi-C (cobertura):").pack(side="left", padx=(6, 0))
        self.cob_hic = tk.StringVar(value="20")
        ttk.Entry(f, textvariable=self.cob_hic, width=5).pack(side="left", padx=2)
        self._boton(f, "Ensamblar", self.parte4)
        self._boton(f, "Usar otro FASTA", self.otro_diploide)
        self.info_dip = ttk.Label(f, text="Levadura (incluida)")
        self.info_dip.pack(side="left", padx=6)
        f = ttk.Frame(p4)
        f.pack(fill="x", pady=(8, 0))
        for txt, fig, nom in (("Cromosomas", visual.fig_cromosomas, "cromosomas"),
                              ("Faseo", visual.fig_faseo_diploide, "faseo_completo"),
                              ("Mapa Hi-C", visual.fig_mapa_hic, "mapa_hic"),
                              ("Comparación", visual.fig_comparacion, "comparacion_completo")):
            self._boton(f, txt, lambda fig=fig, nom=nom: self.ver(4, fig, nom))
        self._boton(f, "Guardar FASTA", lambda: self.guardar(4))
        self._boton(f, "Reporte", self.reporte4)

        f = ttk.Frame(p3)
        f.pack(fill="x")
        self.circular = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Genoma circular (bacterias)", variable=self.circular).pack(side="left", padx=4)
        self._boton(f, "Ensamblar el genoma entero", self.parte3)
        self._boton(f, "Ver mapa", lambda: self.ver(3, visual.fig_completo, "genoma_completo"))
        self._boton(f, "Guardar FASTA", lambda: self.guardar(3))
        ttk.Label(p3, text="Usa toda la secuencia cargada, de 5,000 a 6,000,000 nt. Tarda unos 20 s con 360 mil nt y "
                           "varios minutos con millones.").pack(anchor="w", pady=(8, 0))

        marco = ttk.Frame(root)
        marco.pack(fill="both", expand=True, padx=10, pady=(4, 4))
        self.texto = tk.Text(marco, wrap="word", font=("Courier New", 10), state="disabled")
        barra = ttk.Scrollbar(marco, command=self.texto.yview)
        self.texto.configure(yscrollcommand=barra.set)
        barra.pack(side="right", fill="y")
        self.texto.pack(side="left", fill="both", expand=True)
        self.progreso = ttk.Progressbar(root, mode="indeterminate")
        self.progreso.pack(fill="x", padx=10, pady=(0, 10))
        self.actualizar_info()
        self.revisar_cola()

    # ------------------------------------------------------------- utilidades
    def _boton(self, padre, texto, accion):
        b = ttk.Button(padre, text=texto, command=accion)
        b.pack(side="left", padx=3)
        self.botones.append(b)

    def escribir(self, t, limpiar=False):
        self.texto.configure(state="normal")
        if limpiar:
            self.texto.delete("1.0", tk.END)
        self.texto.insert(tk.END, t + "\n")
        self.texto.see(tk.END)
        self.texto.configure(state="disabled")

    def actualizar_info(self):
        extra = "" if len(self.genoma) >= MIN_GENOMA else f"  (la parte 2 necesita {MIN_GENOMA:,} nt)"
        self.info.configure(text=f"Cargada: {self.nombre}, {len(self.genoma):,} nt{extra}")

    def en_hilo(self, trabajo, al_final):
        """Ejecuta sin congelar la ventana. Tkinter solo se toca desde el hilo principal."""
        for b in self.botones:
            b.state(["disabled"])
        self.progreso.start(12)

        def correr():
            try:
                self.cola.put((al_final, trabajo()))
            except Exception as e:
                self.cola.put((lambda m: messagebox.showerror("Error", m), str(e) or type(e).__name__))
        threading.Thread(target=correr, daemon=True).start()

    def revisar_cola(self):
        while not self.cola.empty():
            accion, dato = self.cola.get()
            if accion != self.escribir:
                self.progreso.stop()
                for b in self.botones:
                    b.state(["!disabled"])
            accion(dato)
        self.root.after(80, self.revisar_cola)

    def cargar(self, dato):
        self.genoma, self.nombre = dato
        self.r1 = self.r2 = self.r3 = None
        self.actualizar_info()
        self.escribir(f"Secuencia lista: {self.nombre}", True)

    # ---------------------------------------------------------------- acciones
    def descargar(self):
        acceso, correo = self.acceso.get().strip(), self.correo.get().strip()
        if not acceso or "@" not in correo:
            messagebox.showinfo("Descargar", "Escribe la accesión y tu correo. NCBI pide un correo de contacto.")
            return
        self.escribir(f"Descargando {acceso} de NCBI...", True)
        self.en_hilo(lambda: io_fasta.descargar_ncbi(acceso, correo), self.cargar)

    def abrir(self):
        ruta = filedialog.askopenfilename(filetypes=[("FASTA", "*.fasta *.fa *.fna"), ("Todos", "*.*")])
        if ruta:
            self.en_hilo(lambda: io_fasta.leer_fasta(ruta), self.cargar)

    def parte1(self):
        try:
            L, copias = int(self.largo.get()), int(self.copias.get())
            error = float(self.error.get().replace(",", "."))
            solape = int(self.solape.get())
            if not (0 <= solape < euler.LARGO and 0 <= error <= 20 and 1 <= copias <= 100):
                raise ValueError
        except ValueError:
            messagebox.showerror("Error", "Revisa los valores: longitud entera, solapamiento de 0 a 29, "
                                 "error de 0 a 20 y copias de 1 a 100.")
            return
        genoma = self.genoma

        def trabajo():
            ini = random.randint(0, max(0, len(genoma) // 2))
            frag, pos = euler.elegir_fragmento(genoma, L, ini, solape=solape)
            return euler.ensamblar(frag, error=error / 100, copias=copias, solape=solape), pos

        def fin(dato):
            self.r1, pos = dato
            r = self.r1
            o, n = r["original"], r["secuencia"]
            # control: la misma cuenta con una sola letra cambiada no debe dar 100
            otra = o[:-1] + ("A" if o[-1] != "A" else "C")
            filtro = f" (vistos al menos {r['minimo']} veces)" if r["minimo"] > 1 else ""
            aviso = "" if solape >= euler.K - 1 else (
                f"Con solapamiento {solape} dos lecturas seguidas no comparten ningún nodo de {euler.K - 1} nt: "
                f"el grafo se parte. Se necesita {euler.K - 1} o más.\n")
            self.escribir(
                f"Fragmento de {len(o)} nt (posición {pos:,}), solapamiento {solape}, error de lectura {error:g} %, copias: {copias}\n"
                f"Lecturas de 30 nt: {len(r['lecturas'])}   K-mers distintos{filtro}: {len(r['kmers'])}\n"
                f"Grafo: {r['grafo'].number_of_nodes()} nodos y {r['grafo'].number_of_edges()} aristas\n"
                f"{r['mensaje']}\n{aviso}\nOriginal:      {o}\n\n"
                f"{'Reconstruida: ' if r['existe'] else 'Tramo más largo:'} {n}\n\n"
                f"Longitud: {len(o)} original, {len(n)} reconstruida. "
                f"Bases coincidentes: {sum(x == y for x, y in zip(o, n))}\n"
                f"Similitud base a base: {euler.texto_similitud(o, n)}\n"
                + ("" if o == n else "Similitud alineada (distancia de edición): "
                   f"{euler.texto_similitud(o, n, euler.similitud_edicion)}\n") +
                f"Control (original con 1 letra cambiada): {euler.texto_similitud(o, otra)}", True)
        self.en_hilo(trabajo, fin)

    def recorrido_texto(self):
        """Muestra el recorrido nodo -> nodo en una ventana y lo guarda como .txt."""
        if not self.r1:
            messagebox.showinfo("Falta un paso", "Primero ejecuta el ensamblaje de esta pestaña.")
            return
        txt = euler.texto_recorrido(self.r1)
        os.makedirs(visual.SALIDA, exist_ok=True)
        ruta = os.path.join(visual.SALIDA, "recorrido_euleriano.txt")
        with open(ruta, "w", encoding="utf-8") as f:
            f.write(txt)
        v = tk.Toplevel(self.root)
        v.title("Recorrido euleriano")
        v.geometry("520x640")
        ttk.Label(v, text=f"{len(self.r1['camino']) - 1:,} aristas. Guardado en resultados/recorrido_euleriano.txt",
                  padding=6).pack(fill="x")
        t = tk.Text(v, font=("Courier New", 11), wrap="none")
        b = ttk.Scrollbar(v, command=t.yview)
        t.configure(yscrollcommand=b.set)
        b.pack(side="right", fill="y")
        t.pack(side="left", fill="both", expand=True)
        t.insert("1.0", txt)
        t.configure(state="disabled")

    def limite(self):
        d = euler.demo_ambiguedad(io_fasta.leer_fasta(io_fasta.FASTA_LOCAL)[0])
        self.escribir(
            "Dos secuencias distintas que comparten la repetición R de 40 nt:\n"
            f"\n1) X R Y R Z R W: {d['s1']}\n\n2) X R Z R Y R W: {d['s2']}\n\n"
            f"¿Mismos k-mers con la misma multiplicidad?  {'Sí' if d['mismos_kmers'] else 'No'}\n"
            f"Hierholzer devuelve un camino válido, pero nada garantiza que sea el original.\n"
            "Por eso Verkko2 agrega lecturas ultralargas y Hi-C (pestaña 2).", True)
        visual.mostrar(visual.fig_ambiguedad(), "ambiguedad")

    def parte2(self):
        try:
            cfg = Config(**{k: int(v.get()) for k, v in self.param.items()})
        except ValueError:
            messagebox.showerror("Error", "Los parámetros deben ser números enteros.")
            return
        if not (cfg.pares_hic >= 0 and 2000 <= cfg.largo_ul <= 20000 and 5 <= cfg.cob_la <= 60):
            messagebox.showerror("Error", "Rangos válidos: Hi-C desde 0, largo UL de 2000 a 20000, cobertura de 5 a 60.")
            return
        self.escribir("Mini-Verkko2", True)
        genoma = self.genoma

        def fin(r):
            self.r2 = r
            self.escribir("\n" + tabla(r))
        self.en_hilo(lambda: ejecutar(genoma, cfg, lambda t: self.cola.put((self.escribir, t))), fin)

    def parte3(self):
        genoma, nombre = self.genoma, self.nombre
        cfg = completo.ConfigCompleto(circular=self.circular.get())
        self.escribir("Genoma completo", True)

        def fin(r):
            self.r3 = r
            self.escribir("\n" + completo.tabla(r))
        self.en_hilo(lambda: completo.ejecutar(genoma, cfg, lambda t: self.cola.put((self.escribir, t)), nombre), fin)

    def otro_diploide(self):
        ruta = filedialog.askopenfilename(filetypes=[("FASTA", "*.fasta *.fa *.fna *.gz"), ("Todos", "*.*")])
        if ruta:
            self.ruta_dip = ruta
            self.info_dip.configure(text=os.path.basename(ruta)[:28])
            self.cromos.set("todos")

    def parte4(self):
        txt, ruta = self.cromos.get().replace(" ", ""), self.ruta_dip
        try:
            cob = int(self.cob_hic.get())
            if not 0 < cob <= 100:
                raise ValueError
        except ValueError:
            messagebox.showerror("Error", "La cobertura Hi-C debe ser un entero de 1 a 100.")
            return
        cr = [c for c in txt.split(",") if c]
        if not cr or txt.lower() == "todos":
            cr = diploide.ROMANOS if ruta == diploide.LEVADURA else None
        self.escribir("Genoma completo diploide", True)

        def fin(r):
            self.r4 = r
            self.escribir("\n" + diploide.tabla(r))
        self.en_hilo(lambda: diploide.ejecutar(diploide.leer_cromosomas(ruta, cr), diploide.ConfigDiploide(cob_hic=cob),
                                               lambda t: self.cola.put((self.escribir, t))), fin)

    def reporte4(self):
        if not self.r4:
            messagebox.showinfo("Falta un paso", "Primero ejecuta el ensamblaje de esta pestaña.")
            return
        ruta = visual.reporte_diploide(self.r4)
        webbrowser.open("file://" + os.path.abspath(ruta))
        self.escribir(f"\nReporte: {ruta}")

    def ver(self, parte, fig, nombre):
        r = (self.r1, self.r2, self.r3, self.r4)[parte - 1]
        if not r:
            messagebox.showinfo("Falta un paso", "Primero ejecuta el ensamblaje de esta pestaña.")
        else:
            visual.mostrar(fig(r), nombre)

    def guardar(self, parte):
        r = (self.r1, self.r2, self.r3, self.r4)[parte - 1]
        if not r:
            messagebox.showinfo("Falta un paso", "Primero ejecuta el ensamblaje de esta pestaña.")
            return
        ruta = filedialog.asksaveasfilename(defaultextension=".fasta", filetypes=[("FASTA", "*.fasta")])
        if ruta:
            io_fasta.guardar_fasta([("ensamblado", r["secuencia"])] if parte == 1 else r["final"], ruta)
            self.escribir(f"\nGuardado en {ruta}")

    def reporte(self):
        if not (self.r1 and self.r2):
            messagebox.showinfo("Falta un paso", "Ejecuta primero las dos pestañas.")
            return
        p, exp = os.path.join(visual.SALIDA, "experimento.json"), None
        if os.path.exists(p):
            with open(p, encoding="utf-8") as f:
                exp = json.load(f)
        ruta = visual.reporte(self.r1, self.r2, exp, os.path.join(visual.SALIDA, "reporte_gui.html"))
        webbrowser.open("file://" + os.path.abspath(ruta))
        self.escribir(f"\nReporte: {ruta}")


if __name__ == "__main__":
    raiz = tk.Tk()
    App(raiz)
    raiz.mainloop()
