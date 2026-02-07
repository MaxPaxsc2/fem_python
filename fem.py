import math
import sys
import gc

# ==========================================
#   MODULO 1: UTILIDADES Y MATEMATICAS
# ==========================================
class MathLib:
    EPSILON = 1e-9

    @staticmethod
    def zeros(f, c): 
        return [[0.0]*c for _ in range(f)]

    @staticmethod
    def transponer(M): 
        return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]

    @staticmethod
    def mult_matrices(A, B):
        if len(A[0]) != len(B): return []
        C = [[0.0]*len(B[0]) for _ in range(len(A))]
        for i in range(len(A)):
            for j in range(len(B[0])):
                s = 0.0
                for k in range(len(A[0])): s += A[i][k] * B[k][j]
                C[i][j] = s
        return C

    @staticmethod
    def mult_matriz_vector(M, v):
        res = [0.0]*len(M)
        for i in range(len(M)):
            s = 0.0
            for j in range(len(v)): s += M[i][j] * v[j]
            res[i] = s
        return res

    @staticmethod
    def resolver_gauss(K, F):
        n = len(F)
        M = [K[i][:] + [F[i]] for i in range(n)]
        
        for i in range(n):
            pivot_idx = i
            for k in range(i+1, n):
                if abs(M[k][i]) > abs(M[pivot_idx][i]): pivot_idx = k
            M[i], M[pivot_idx] = M[pivot_idx], M[i]
            
            piv = M[i][i]
            if abs(piv) < 1e-15:
                print("\n! ERROR: MATRIZ SINGULAR (Fila {})".format(i+1))
                print(" Causas probables:")
                print(" 1. Estructura inestable (mecanismo)")
                print(" 2. Faltan restricciones (apoyos)")
                print(" 3. Unidades inconsistentes (E muy pequeño)")
                sys.exit(1) # Detener programa
            
            inv_piv = 1.0 / piv
            for j in range(i, n+1): M[i][j] *= inv_piv
            
            for k in range(n):
                if k != i:
                    factor = M[k][i]
                    for j in range(i, n+1): M[k][j] -= factor * M[i][j]
        return [M[i][n] for i in range(n)]

    @staticmethod
    def calcular_enf_trap(tipo, L, c, s, w1, w2, gdl_pn, es_axial=False):
        size = 2 * gdl_pn
        f_loc = [0.0] * size
        
        idx_u1, idx_v1 = 0, 1
        idx_u2, idx_v2 = gdl_pn, gdl_pn + 1
        
        if es_axial:
            f_u1 = (L / 6.0) * (2*w1 + w2)
            f_u2 = (L / 6.0) * (w1 + 2*w2)
            f_loc[idx_u1] = f_u1
            f_loc[idx_u2] = f_u2
        else:
            f_loc[idx_v1] = (L / 20.0) * (7*w1 + 3*w2)
            f_loc[idx_v2] = (L / 20.0) * (3*w1 + 7*w2)
            
            if tipo == 2 and gdl_pn == 3:
                idx_th1, idx_th2 = 2, 5
                f_loc[idx_th1] = (L**2 / 60.0) * (3*w1 + 2*w2)
                f_loc[idx_th2] = -(L**2 / 60.0) * (2*w1 + 3*w2)
        
        f_g = [0.0] * size
        
        # Nodo 1
        u1_l = f_loc[idx_u1]; v1_l = f_loc[idx_v1]
        f_g[idx_u1] = c*u1_l - s*v1_l  
        f_g[idx_v1] = s*u1_l + c*v1_l  
        if gdl_pn == 3: f_g[2] = f_loc[2] 
        
        # Nodo 2
        u2_l = f_loc[idx_u2]; v2_l = f_loc[idx_v2]
        f_g[idx_u2] = c*u2_l - s*v2_l  
        f_g[idx_v2] = s*u2_l + c*v2_l  
        if gdl_pn == 3: f_g[5] = f_loc[5] 
            
        return f_g

    # --- NUEVO METODO: Carga Puntual Completa (Axial + Transversal) ---
    @staticmethod
    def viga_carga_puntual_completa(Qx, Qy, a, L, c, s, gdl_pn):
        # Qx: Carga axial, Qy: Carga transversal
        # a: distancia desde nodo i
        b = L - a
        f_loc = [0.0] * (2 * gdl_pn)
        
        # 1. Componente Axial (Nodos i, j en gdl 0 y gdl_pn)
        if abs(Qx) > 1e-12:
            N1 = 1.0 - (a/L); N2 = a/L
            f_loc[0] += Qx * N1      # u1
            f_loc[gdl_pn] += Qx * N2 # u2

        # 2. Componente Transversal (Viga)
        if abs(Qy) > 1e-12 and gdl_pn == 3: # Solo si tiene giro
            # Reacciones verticales
            R1 = (Qy * b**2 / L**3) * (3*a + b)
            R2 = (Qy * a**2 / L**3) * (a + 3*b)
            # Momentos de empotramiento
            M1 = (Qy * a * b**2) / L**2
            M2 = -(Qy * a**2 * b) / L**2
            
            # Asignar a vector local (Indices: u, v, th)
            f_loc[1] += R1  # v1
            f_loc[2] += M1  # th1
            f_loc[gdl_pn+1] += R2 # v2
            f_loc[gdl_pn+2] += M2 # th2

        # 3. Rotar a Global: F_glob = T_transpuesta * f_loc
        f_glob = [0.0] * len(f_loc)
        
        # Nodo 1
        f_glob[0] = c*f_loc[0] - s*f_loc[1] # Fx1
        f_glob[1] = s*f_loc[0] + c*f_loc[1] # Fy1
        if gdl_pn == 3: f_glob[2] = f_loc[2] # Mz1
        
        # Nodo 2
        offset = gdl_pn
        f_glob[offset] = c*f_loc[offset] - s*f_loc[offset+1] # Fx2
        f_glob[offset+1] = s*f_loc[offset] + c*f_loc[offset+1] # Fy2
        if gdl_pn == 3: f_glob[offset+2] = f_loc[offset+2] # Mz2
            
        return f_glob

    # --- NUEVO METODO: Rotacion de Sistema Nodal ---
    @staticmethod
    def rotar_nodo_sistema(K, F, nodo_idx, angulo_grados, gdl_pn):
        # Transforma K y F para un nodo específico rotando sus ejes X-Y
        if abs(angulo_grados) < 1e-9: return
        idx_u = nodo_idx * gdl_pn
        idx_v = idx_u + 1
        if idx_u >= len(F) or idx_v >= len(F):
            print("! Error: Nodo {} fuera de rango".format(nodo_idx + 1))
            # O usar raise ValueError como sugiere el PDF si prefieres que se detenga
            return
        
        rad = math.radians(angulo_grados)
        c = math.cos(rad); s = math.sin(rad)
        
        # Indices del nodo en la matriz global
        idx_u = nodo_idx * gdl_pn
        idx_v = idx_u + 1
        
        # Se recomienda hacerlo iterando sobre toda la matriz K (n x n)
        n = len(K)
        
        # Paso 1: Rotar F (F' = T^t * F)
        Fx = F[idx_u]; Fy = F[idx_v]
        F[idx_u] = c*Fx + s*Fy  # Fx'
        F[idx_v] = -s*Fx + c*Fy # Fy'
        
        # Paso 2: Rotar K. K_new = T^t * K * T
        # Rotar Filas
        for k in range(n):
            Kxu = K[idx_u][k]; Kyu = K[idx_v][k]
            K[idx_u][k] = c*Kxu + s*Kyu
            K[idx_v][k] = -s*Kxu + c*Kyu
            
        # Rotar Columnas (sobre la matriz con filas ya rotadas)
        for k in range(n):
            Kux = K[k][idx_u]; Kuy = K[k][idx_v]
            K[k][idx_u] = c*Kux + s*Kuy
            K[k][idx_v] = -s*Kux + c*Kuy

    # --- FUNCIONES CST ---
    @staticmethod
    def area_triangulo(x, y):
        return 0.5 * abs(x[0]*(y[1]-y[2]) + x[1]*(y[2]-y[0]) + x[2]*(y[0]-y[1]))

    @staticmethod
    def cst_carga_cuerpo(coords, t, qx, qy):
        x = [c[0] for c in coords]; y = [c[1] for c in coords]
        A = MathLib.area_triangulo(x, y)
        Fx = (1.0/3.0) * qx * t * A
        Fy = (1.0/3.0) * qy * t * A
        return [Fx, Fy, Fx, Fy, Fx, Fy]

    @staticmethod
    def cst_carga_borde(coords, borde_idx, t, px, py):
        idx_a = borde_idx
        idx_b = (borde_idx + 1) % 3
        xa, ya = coords[idx_a]; xb, yb = coords[idx_b]
        L = math.sqrt((xb-xa)**2 + (yb-ya)**2)
        vx = 0.5 * px * t * L
        vy = 0.5 * py * t * L
        f_g = [0.0] * 6
        f_g[2*idx_a] = vx; f_g[2*idx_a+1] = vy
        f_g[2*idx_b] = vx; f_g[2*idx_b+1] = vy
        return f_g

    @staticmethod
    def cst_carga_puntual(coords, xp, yp, Qx, Qy):
        x = [c[0] for c in coords]; y = [c[1] for c in coords]
        det = x[0]*(y[1]-y[2]) + x[1]*(y[2]-y[0]) + x[2]*(y[0]-y[1])
        N = [
            ((x[1]*y[2]-x[2]*y[1]) + (y[1]-y[2])*xp + (x[2]-x[1])*yp) / det,
            ((x[2]*y[0]-x[0]*y[2]) + (y[2]-y[0])*xp + (x[0]-x[2])*yp) / det,
            ((x[0]*y[1]-x[1]*y[0]) + (y[0]-y[1])*xp + (x[1]-x[0])*yp) / det
        ]
        f_g = [0.0] * 6
        for i in range(3):
            f_g[2*i]   = Qx * N[i]
            f_g[2*i+1] = Qy * N[i]
        return f_g

# ==========================================
#   MODULO 2: INPUT / OUTPUT
# ==========================================
class IOHelper:
    @staticmethod
    def input_num(msg, tipo=float):
        while True:
            val = input(msg)
            if val.strip().lower() == "salir": sys.exit()
            try:
                if val == "": return None
                return tipo(val)
            except: print("! Use números.")

    @staticmethod
    def print_bloques(M, titulo, solo_diag=False):
        if not M or len(M) == 0:
            print("\n" + "="*28)
            print("MATRIZ: " + str(titulo))
            print(" [ No disponible para este elemento ]")
            return
        rows = len(M); cols = len(M[0])
        max_val = max(max(abs(x) for x in r) for r in M) if rows>0 else 0
        print("\n" + "="*28)
        print("MATRIZ: " + str(titulo))
        if max_val < 1e-9: print(" [ Matriz Nula ]"); return

        exp = int(math.floor(math.log10(max_val)))
        factor = 10**exp
        print(" FACTOR: 10^" + str(exp) + "\n" + "="*28)

        for r_start in range(0, rows, 6):
            r_end = min(r_start + 6, rows)
            for c_start in range(0, cols, 6):
                c_end = min(c_start + 6, cols)
                print("\n>> BLOQUE: F({}-{}) C({}-{})".format(r_start+1, r_end, c_start+1, c_end))
                print("-" * 28)
                for i in range(r_start, r_end):
                    linea = ""
                    for j in range(c_start, c_end):
                        if solo_diag and j < i: linea += "    .    "
                        else:
                            v = M[i][j] / factor
                            if abs(v) < 1e-5: linea += " 0.0000 "
                            else: linea += "{:>7.4f} ".format(v)
                    print(linea)
                if rows > 6 or cols > 6: input("[Enter] sig. bloque...")

    @staticmethod
    def print_sistema_visual(K, F, labels):
        n = len(K)
        if n == 0: return
        max_val = max(max(abs(x) for x in r) for r in K) if K else 0
        exp = int(math.floor(math.log10(max_val))) if max_val > 1e-9 else 0
        factor = 10**exp

        print("\n" + "="*30 + "\n SIS. REDUCIDO (K: 10^{})".format(exp))
        print(" " * 6 + " ".join(["{:>7}".format(l) for l in labels]) + "       {F}")
        for i in range(n):
            line = "{:>4}| ".format(labels[i])
            for val in K[i]:
                v = val / factor
                line += "  0.000 " if abs(v) < 1e-5 else "{:7.3f} ".format(v)
            f_val = F[i]
            f_str = "    0   " if abs(f_val) < 1e-9 else "{: .2e}".format(f_val)
            print(line + "| = {" + f_str + "}")

# ==========================================
#   MODULO 3: ESTRUCTURA DE DATOS
# ==========================================
class DataModel:
    def __init__(self):
        self.nn = 0; self.ne = 0
        self.gdl_pn = 2 
        self.ndof = 0
        self.coords = []
        self.angulos_nodos = [] # NUEVO: Almacena angulos de inclinacion
        self.K_glob = []
        self.F_therm = []
        self.elem_store = []
        self.datos_elems = []
        self.F_glob = []; self.Restr = []; self.U_imp = []
        self.U_final = [] 
        self.U_crudo = []
        self.R_final = [] # <--- NUEVO: Lista para guardar Reacciones Globales
        self.K_red = []; self.F_red = []; self.mapa_gdl = []
# ==========================================
#   MODULO PRINCIPAL
# ==========================================
class EstructuraFEM:
    def __init__(self):
        self.data = DataModel()

    def modulo_geometria(self):
        print("=== GEOMETRIA Y PROPIEDADES ===")
        print("(Recuerda: Unidades sugeridas N, mm, MPa)")
        try:
            self.data.nn = IOHelper.input_num("Total Nodos: ", int)
            self.data.ne = IOHelper.input_num("Total Elementos: ", int)
            modo_viga = IOHelper.input_num("Analisis con Flexión/Vigas? (1:Si 0:No): ", int)
            self.data.gdl_pn = 3 if modo_viga == 1 else 2
            use_therm = IOHelper.input_num("Incluir Térmico? (1:Si 0:No): ", int)
        except: return False

        print("\n--- COORDENADAS ---")
        self.data.angulos_nodos = [0.0] * self.data.nn # Inicializar angulos
        for i in range(self.data.nn):
            print("Nodo {}".format(i+1))
            self.data.coords.append((IOHelper.input_num(" x: "), IOHelper.input_num(" y: ")))

        self.data.ndof = self.data.gdl_pn * self.data.nn
        self.data.K_glob = MathLib.zeros(self.data.ndof, self.data.ndof)
        self.data.F_therm = [0.0] * self.data.ndof

        for i in range(self.data.ne):
            print("\n--- Elem {} ---".format(i+1))
            msg_tipo = "Tipo (1=Barra, 3=CST): " if self.data.gdl_pn==2 else "Tipo (1=Bar, 2=Vig, 3=CST): "
            tipo = IOHelper.input_num(msg_tipo, int)
            
            if tipo == 2 and self.data.gdl_pn == 2:
                print("! Error: Active 'Flexión' al inicio para usar Vigas.")
                return False

            temp_dict = {'id': i+1, 'tipo': tipo}
            alpha = 0.0
            if use_therm == 1:
                val_a = IOHelper.input_num("Coef Alpha (e-6) [Enter=0]: ")
                if val_a: alpha = val_a * 1e-6
                # MODIFICACION: Ya no pedimos DeltaT aqui para elementos lineales, se pide dentro de ensamblar

            if tipo == 3:
                n = [IOHelper.input_num("N1: ",int)-1, IOHelper.input_num("N2: ",int)-1, IOHelper.input_num("N3: ",int)-1]
            else:
                n = [IOHelper.input_num("N1: ",int)-1, IOHelper.input_num("N2: ",int)-1]

            if tipo == 1 or tipo == 2: self._ensamblar_lineal(tipo, n, alpha, temp_dict)
            elif tipo == 3: 
                # Para CST mantenemos DeltaT simple por ahora o se puede adaptar
                val_dt = 0.0
                if alpha != 0: val_dt = IOHelper.input_num("Delta T: ") or 0.0
                self._ensamblar_cst(n, alpha, val_dt, temp_dict)

            self.data.elem_store.append(temp_dict)
            gc.collect()
        return True

    def _ensamblar_lineal(self, tipo, n, alpha, temp_dict):
        E = IOHelper.input_num("E: "); A_sec = IOHelper.input_num("A: ")
        I_in = 0.0
        if tipo == 2: I_in = IOHelper.input_num("I: ")
        
        # --- MODIFICACION TERMICA ---
        deltaT_prom = 0.0
        DT_grad = 0.0  # Diferencia de temperatura para flexión
        h = 1.0
        
        if abs(alpha) > 1e-15:
            # Para ambos (Barra y Viga) pedimos el Delta T uniforme
            deltaT_prom = IOHelper.input_num("Delta T Uniforme: ") or 0.0
            
            if tipo == 2: # Solo si es viga preguntamos por el gradiente
                op_grad = IOHelper.input_num("¿Hay Gradiente? (1:Si 0:No): ", int) or 0
                if op_grad == 1:
                    t_sup = IOHelper.input_num(" T_sup: ") or 0.0
                    t_inf = IOHelper.input_num(" T_inf: ") or 0.0
                    h = IOHelper.input_num(" Altura h: ") or 1.0
                    # Recalculamos el promedio y definimos el gradiente
                    deltaT_prom = (t_sup + t_inf) / 2.0
                    DT_grad = (t_sup - t_inf ) 

        self.data.datos_elems.append([tipo, n[0], n[1], -1, E, A_sec, I_in, alpha, deltaT_prom])

        x1, y1 = self.data.coords[n[0]]; x2, y2 = self.data.coords[n[1]]
        L = math.sqrt((x2-x1)**2 + (y2-y1)**2)
        c, s = (x2-x1)/L, (y2-y1)/L
        size = 2 * self.data.gdl_pn 
        Ke = MathLib.zeros(size, size)
        k_ax = (E*A_sec)/L
        
        idx_u1, idx_u2 = 0, self.data.gdl_pn
        Ke[idx_u1][idx_u1] = k_ax;  Ke[idx_u1][idx_u2] = -k_ax
        Ke[idx_u2][idx_u1] = -k_ax; Ke[idx_u2][idx_u2] = k_ax
        
        if tipo == 2 and self.data.gdl_pn == 3:
            k1=12*E*I_in/L**3; k2=6*E*I_in/L**2; k3=4*E*I_in/L; k4=2*E*I_in/L
            Ke[1][1]=k1;  Ke[1][2]=k2;  Ke[1][4]=-k1; Ke[1][5]=k2
            Ke[2][1]=k2;  Ke[2][2]=k3;  Ke[2][4]=-k2; Ke[2][5]=k4
            Ke[4][1]=-k1; Ke[4][2]=-k2; Ke[4][4]=k1;  Ke[4][5]=-k2
            Ke[5][1]=k2;  Ke[5][2]=k4;  Ke[5][4]=-k2; Ke[5][5]=k3

        T = MathLib.zeros(size, size)
        for nodo in range(2):
            base_idx = nodo * self.data.gdl_pn
            T[base_idx][base_idx] = c;   T[base_idx][base_idx+1] = s
            T[base_idx+1][base_idx] = -s; T[base_idx+1][base_idx+1] = c
            if self.data.gdl_pn == 3: T[base_idx+2][base_idx+2] = 1.0 

        Kg_e = MathLib.mult_matrices(MathLib.transponer(T), MathLib.mult_matrices(Ke, T))
        dofs = []
        for nodo_idx in n:
            start = nodo_idx * self.data.gdl_pn
            for k in range(self.data.gdl_pn): dofs.append(start + k)

        for r in range(size):
            for col in range(size): self.data.K_glob[dofs[r]][dofs[col]] += Kg_e[r][col]
        
        # --- CARGAS TERMICAS (AXIAL Y FLEXION) ---
        if abs(alpha) > 1e-15:
            # 1. Axial
            P_t = E * A_sec * alpha * deltaT_prom
            
            # 2. Momento (Solo vigas)
            #DT_grad = (T_inf - T_sup)
            M_t = 0.0
            if tipo == 2 and h > 1e-9:
                M_t = (E * I_in * alpha * DT_grad) / h
            
            f_loc = [0.0]*size
            f_loc[idx_u1] = -P_t; f_loc[idx_u2] = P_t
            
            if tipo == 2 and self.data.gdl_pn == 3:
                 # M1 antihorario negativo?, M2 horario positivo?
                 # Curvatura positiva (sonrisa) requiere momentos positivos en extremos?
                 # Convencion estandar FEM: -M_t en nodo 1, +M_t en nodo 2 para gradiente positivo
                 f_loc[2] = -M_t
                 f_loc[5] = M_t
            
            f_glob = MathLib.mult_matriz_vector(MathLib.transponer(T), f_loc)
            for k in range(size): self.data.F_therm[dofs[k]] += f_glob[k]
            
        temp_dict['Ke'] = Kg_e; temp_dict['T'] = T; temp_dict['K_loc'] = Ke

    def _ensamblar_cst(self, n, alpha, deltaT, temp_dict):
        E = IOHelper.input_num("E: ")
        nu = IOHelper.input_num("nu: ")
        th = IOHelper.input_num("t: ")
        
        # --- NUEVA OPCION: Seleccionar modo ---
        print(" 1: Tension Plana (Chapas)")
        print(" 2: Deformacion Plana (Presas/Tuneles)")
        modo = IOHelper.input_num(" Seleccione: ", int) or 1
        
        self.data.datos_elems.append([3, n[0], n[1], n[2], E, nu, th, alpha, deltaT])
        
        # Geometría básica (se mantiene igual)
        x = [self.data.coords[i][0] for i in n]
        y = [self.data.coords[i][1] for i in n]
        A = 0.5 * abs(x[0]*(y[1]-y[2]) + x[1]*(y[2]-y[0]) + x[2]*(y[0]-y[1]))
        if A < 1e-10:
            print("="*30)
            print("! ERROR FATAL: Nodos colineales (Area 0)")
            print(" Elemento ID: {}".format(temp_dict['id']))
            # Detener ejecución inmediatamente para no ensuciar la memoria
            sys.exit(1)
        b = [y[1]-y[2], y[2]-y[0], y[0]-y[1]]
        g = [x[2]-x[1], x[0]-x[2], x[1]-x[0]]
        
        B = MathLib.zeros(3,6)
        for i in range(3):
            B[0][2*i]=b[i]; B[1][2*i+1]=g[i]; B[2][2*i]=g[i]; B[2][2*i+1]=b[i]
        for r in range(3):
            for c in range(6): B[r][c] /= (2*A)

        # --- LOGICA DE LA MATRIZ D MODIFICADA ---
        if modo == 1:
            # TENSION PLANA (Original)
            f = E / (1 - nu**2)
            D = [[f,      f*nu,   0],
                 [f*nu,   f,      0],
                 [0,      0,      f*(1-nu)/2]]
        else:
            # DEFORMACION PLANA (Nueva)
            f = E / ((1 + nu) * (1 - 2*nu))
            D = [[f*(1-nu), f*nu,     0],
                 [f*nu,     f*(1-nu), 0],
                 [0,        0,        f*(1-2*nu)/2]]
        Kg_e = [[v*th*A for v in r] for r in MathLib.mult_matrices(MathLib.transponer(B), MathLib.mult_matrices(D, B))]
        temp_dict['B'] = B; temp_dict['D'] = D; temp_dict['Ke'] = Kg_e
        
        dofs_cst = []
        for nodo_idx in n:
            base = nodo_idx * self.data.gdl_pn
            dofs_cst.append(base); dofs_cst.append(base+1)
        for r in range(6):
            for c in range(6): self.data.K_glob[dofs_cst[r]][dofs_cst[c]] += Kg_e[r][c]
        if abs(alpha*deltaT) > 1e-15:
            sig_0 = MathLib.mult_matriz_vector(D, [alpha*deltaT, alpha*deltaT, 0.0])
            prod = MathLib.mult_matriz_vector(MathLib.transponer(B), sig_0)
            for k in range(6): self.data.F_therm[dofs_cst[k]] += prod[k] * (A*th)

    def _aplicar_rotacion_nodos(self):
        print("\n--- ROTACION DE EJES NODALES ---")
        count = 0
        for i, ang in enumerate(self.data.angulos_nodos):
            if abs(ang) > 1e-9:
                MathLib.rotar_nodo_sistema(self.data.K_glob, self.data.F_glob, i, ang, self.data.gdl_pn)
                count += 1
        if count > 0: print(" > Se rotaron {} nodos. (Las restricciones son locales)".format(count))

    def modulo_condiciones_borde(self):
        print("\n=== CONDICIONES DE BORDE ===")
        self.data.F_glob = list(self.data.F_therm)
        self.data.Restr = [0]*self.data.ndof
        self.data.U_imp = [0.0]*self.data.ndof
        labels_force = ["Fx", "Fy"]
        if self.data.gdl_pn == 3: labels_force.append("Mz")

        print("\n--- CARGAS NODALES ---")
        nc = IOHelper.input_num("Cant. Nodos con Carga: ", int) or 0
        for _ in range(nc):
            nid = IOHelper.input_num("Nodo ID: ", int)-1
            print("Cargas N{}".format(nid+1))
            for k, lab in enumerate(labels_force):
                val = IOHelper.input_num(" {}: ".format(lab))
                if val: self.data.F_glob[nid*self.data.gdl_pn + k] += val

        # --- SECCION MEJORADA: CARGAS DISTRIBUIDAS / INTERNAS ---
        print("\n--- CARGAS DISTRIBUIDAS / INTERNAS ---")
        nd = IOHelper.input_num("Cant. Casos de Carga: ", int) or 0
        for _ in range(nd):
            eid = IOHelper.input_num("ID Elemento: ", int) - 1
            info = self.data.datos_elems[eid]
            tipo_elem = info[0] # 1:Bar, 2:Vig, 3:CST

            if tipo_elem == 3:
                print(" Carga CST (Elem " + str(eid+1) + ")")
                print(" 1:q Cuerpo(qx,qy) 2:p Borde 3:Q Puntual")
                op_cst = IOHelper.input_num(" Opcion: ", int)
                
                n_ids = info[1:4] 
                coords_tri = [self.data.coords[i] for i in n_ids]
                t_esp = info[6]
                fg = [0.0]*6

                if op_cst == 1:
                    qx = IOHelper.input_num(" qx (Vol): ") or 0.0
                    qy = IOHelper.input_num(" qy (Vol): ") or 0.0
                    fg = MathLib.cst_carga_cuerpo(coords_tri, t_esp, qx, qy)
                elif op_cst == 2:
                    print(" Borde: 0(N1-N2), 1(N2-N3), 2(N3-N1)")
                    b_idx = IOHelper.input_num(" Indice: ", int)
                    px = IOHelper.input_num(" px (Normal): ") or 0.0
                    py = IOHelper.input_num(" py (Tang.): ") or 0.0
                    fg = MathLib.cst_carga_borde(coords_tri, b_idx, t_esp, px, py)
                elif op_cst == 3:
                    xp = IOHelper.input_num(" x interno: "); yp = IOHelper.input_num(" y interno: ")
                    Qx = IOHelper.input_num(" Qx (F): ") or 0.0
                    Qy = IOHelper.input_num(" Qy (F): ") or 0.0
                    fg = MathLib.cst_carga_puntual(coords_tri, xp, yp, Qx, Qy)

                dofs = []
                for n_idx in n_ids:
                    base = n_idx * self.data.gdl_pn
                    dofs.append(base); dofs.append(base+1)
                for k in range(6): self.data.F_glob[dofs[k]] += fg[k]

            elif tipo_elem in [1, 2]:
                print(" Elem Lineal " + str(eid+1))
                print(" (Eje x local: N1->N2)")
                print(" 1:Distribuida(q/p) 2:Puntual Interna")
                op_lin = IOHelper.input_num(" Opcion: ", int)

                n1, n2 = info[1], info[2]
                x1, y1 = self.data.coords[n1]; x2, y2 = self.data.coords[n2]
                L = math.sqrt((x2-x1)**2 + (y2-y1)**2)
                c, s = (x2-x1)/L, (y2-y1)/L

                if op_lin == 1:
                    print(" Tipo: 0:Transv(q) 1:Axial(p)")
                    tipo_d = IOHelper.input_num(" Opcion: ", int)
                    es_axial = (tipo_d == 1)
                    
                    print(" (Hacia abajo en y-local: valor negativo)")
                    w_i = IOHelper.input_num(" w Inicio: ") or 0.0
                    w_j = IOHelper.input_num(" w Fin (Enter=Uniforme): ")
                    if w_j is None: w_j = w_i # Atajo inteligente para carga uniforme
                    
                    fg = MathLib.calcular_enf_trap(tipo_elem, L, c, s, w_i, w_j, self.data.gdl_pn, es_axial)
                    dofs = []
                    for n_idx in [n1, n2]:
                        for k in range(self.data.gdl_pn): dofs.append(n_idx*self.data.gdl_pn + k)
                    for k in range(len(fg)): self.data.F_glob[dofs[k]] += fg[k]

                elif op_lin == 2:
                    print(" (Cargas en ejes LOCALES)")
                    Qx = IOHelper.input_num(" Carga Axial Qx: ") or 0.0
                    Qy = 0.0
                    if tipo_elem == 2: Qy = IOHelper.input_num(" Carga Transv Qy: ") or 0.0
                    
                    a_dist = IOHelper.input_num(" Distancia a (L=" + str(round(L,2)) + "): ")
                    f_res = MathLib.viga_carga_puntual_completa(Qx, Qy, a_dist, L, c, s, self.data.gdl_pn)
                    
                    # Ensamblar Nodo 1 y 2
                    for node_idx, offset in [(n1, 0), (n2, self.data.gdl_pn)]:
                        base = node_idx * self.data.gdl_pn
                        for k in range(self.data.gdl_pn):
                            self.data.F_glob[base + k] += f_res[offset + k]
                    print(" > Carga puntual agregada.")
                    
        # --- SECCION NUEVA: DEFINIR APOYOS INCLINADOS ---
        print("\n--- INCLINACION DE APOYOS ---")
        num_inc = IOHelper.input_num("Nodos con apoyo inclinado? (Cant): ", int) or 0
        for _ in range(num_inc):
             nid = IOHelper.input_num("Nodo ID: ", int) - 1
             ang = IOHelper.input_num("Angulo (grados): ")
             self.data.angulos_nodos[nid] = ang
        
        # APLICAR ROTACION ANTES DE DEFINIR RESTRICCIONES
        self._aplicar_rotacion_nodos()

        print("\n--- APOYOS (RESTRICCIONES) ---")
        print("(Nota: Si rotó el nodo, X es el eje inclinado)")
        nr = IOHelper.input_num("Cant. Nodos Apoyados: ", int)
        for _ in range(nr):
            nid = IOHelper.input_num("Nodo ID: ", int) - 1
            idx_base = nid * self.data.gdl_pn
            print("Nodo {}".format(nid+1))
            
            # Menú simplificado y más claro
            print(" 1:Fijo/Emp., 2:Articulado, 3:Manual")
            tipo = IOHelper.input_num(" Opcion: ", int)
            r_vec = [0] * self.data.gdl_pn
            
            if tipo == 1: 
                # Bloquea todo: (u, v) en barras o (u, v, theta) en vigas
                r_vec = [1] * self.data.gdl_pn 
            
            elif tipo == 2: 
                # Bloquea solo desplazamientos, el giro queda libre (r_vec[2]=0)
                r_vec[0] = 1
                r_vec[1] = 1
            
            elif tipo == 3:
                labels_disp = ["Dx", "Dy"]
                if self.data.gdl_pn == 3: labels_disp.append("Giro")
                for k, lab in enumerate(labels_disp):
                    msg = " {} Fijo? (1:Si / 0:No): ".format(lab)
                    if IOHelper.input_num(msg, int) == 1: 
                        r_vec[k] = 1
            
            # Guardar en el vector global de restricciones
            for k in range(self.data.gdl_pn):
                if r_vec[k] == 1: 
                    self.data.Restr[idx_base + k] = 1

        print("\n--- DESPL. IMPUESTOS ---")
        ni = IOHelper.input_num("Cant. Nodos con Desp.: ", int)
        for _ in range(ni):
            nid = IOHelper.input_num("ID Nodo: ", int) - 1
            idx_base = nid * self.data.gdl_pn
            print("Valor Delta (Libre=Enter)")
            vals = [IOHelper.input_num(" Dx: "), IOHelper.input_num(" Dy: ")]
            if self.data.gdl_pn == 3: vals.append(IOHelper.input_num(" Giro: "))
            for k, val in enumerate(vals):
                if val is not None:
                    self.data.Restr[idx_base + k] = 1
                    self.data.U_imp[idx_base + k] = val

    def modulo_calculo(self):
        print("\n=== SOLUCION DEL SISTEMA ===")
        # Solver del sistema reducido (Mantiene la logica del sistema mixto)
        F_mod = self.data.F_glob[:]
        for i in range(self.data.ndof):
            if self.data.Restr[i] == 0:
                for j in range(self.data.ndof):
                    if self.data.Restr[j] == 1 and abs(self.data.U_imp[j]) > 1e-12:
                        F_mod[i] -= self.data.K_glob[i][j] * self.data.U_imp[j]
        
        self.data.K_red = []; self.data.F_red = []; self.data.mapa_gdl = []
        for i in range(self.data.ndof):
            if self.data.Restr[i] == 0:
                self.data.mapa_gdl.append(i); self.data.F_red.append(F_mod[i])
                self.data.K_red.append([self.data.K_glob[i][j] for j in range(self.data.ndof) if self.data.Restr[j] == 0])
        
        if not self.data.K_red: print("! Estructura estática."); U_sol = []
        else:
            print("Resolviendo {} Ecuaciones...".format(len(self.data.F_red)))
            try: U_sol = MathLib.resolver_gauss(self.data.K_red, self.data.F_red)
            except: print("! Error: Matriz Singular"); return False

        # --- 1. RECUPERAR SOLUCION CRUDA (MIXTA) ---
        # U_crudo contiene: Globales en nodos normales, Locales en nodos rotados
        U_crudo = [0.0]*self.data.ndof
        c = 0
        for i in range(self.data.ndof):
            if self.data.Restr[i] == 0: U_crudo[i] = U_sol[c]; c += 1
            else: U_crudo[i] = self.data.U_imp[i]
        self.data.U_crudo = list(U_crudo)
        # --- 2. TRANSFORMAR U CRUDO -> U GLOBAL FINAL ---
        # Convertimos todo a X, Y Global para el reporte principal
        self.data.U_final = list(U_crudo)
        for i, ang in enumerate(self.data.angulos_nodos):
            if abs(ang) > 1e-9:
                base = i * self.data.gdl_pn
                up = U_crudo[base]; vp = U_crudo[base+1] # u', v'
                # Des-rotar: u = u'cos - v'sin ...
                rad = math.radians(ang)
                co = math.cos(rad); si = math.sin(rad)
                self.data.U_final[base]   = up*co - vp*si
                self.data.U_final[base+1] = up*si + vp*co

        print("\n>>> DESPLAZAMIENTOS GLOBALES (X, Y)")
        head = "N |    Dx         |    Dy"
        if self.data.gdl_pn == 3: head += "         |    Giro"
        print(head)
        for i in range(self.data.nn):
            b = i*self.data.gdl_pn
            l = "{} | {: .3e} | {: .3e}".format(i+1, self.data.U_final[b], self.data.U_final[b+1])
            if self.data.gdl_pn == 3: l += " | {: .3e}".format(self.data.U_final[b+2])
            print(l)

        # --- 3. CALCULAR REACCIONES Y PASAR A GLOBAL ---
        # F_int_mixed = K_mixed * U_mixed
        F_int_mixed = MathLib.mult_matriz_vector(self.data.K_glob, U_crudo)
        
        self.data.R_final = [0.0]*self.data.ndof # Vector de Reacciones Globales
        
        # Primero calculamos la reaccion "cruda" (local al nodo rotado)
        R_mixed = [0.0]*self.data.ndof
        for i in range(self.data.ndof):
            if self.data.Restr[i] == 1:
                # F_glob aqui ya estaba rotada en modulo_condiciones, asi que es consistente
                R_mixed[i] = F_int_mixed[i] - self.data.F_glob[i]
        
        # Ahora des-rotamos las fuerzas igual que los desplazamientos
        self.data.R_final = list(R_mixed)
        for i, ang in enumerate(self.data.angulos_nodos):
            if abs(ang) > 1e-9:
                base = i * self.data.gdl_pn
                fx_p = R_mixed[base]; fy_p = R_mixed[base+1]
                
                # Transformar fuerza local a global
                rad = math.radians(ang)
                co = math.cos(rad); si = math.sin(rad)
                
                self.data.R_final[base]   = fx_p*co - fy_p*si # Rx Global
                self.data.R_final[base+1] = fx_p*si + fy_p*co # Ry Global

        print("\n>>> REACCIONES GLOBALES (X, Y)")
        labs = ["Rx","Ry","Mz"]
        hay = False
        for i in range(self.data.ndof):
            if abs(self.data.R_final[i]) > 1e-5:
                hay = True
                print(" N{}_{}: {:.3f}".format((i//self.data.gdl_pn)+1, labs[i%self.data.gdl_pn], self.data.R_final[i]))
        if not hay: print(" (Sin reacciones)")
        
        return True

    def modulo_postproceso(self):
        while True:
            print("\n" + "-"*25 + "\n MENU FINAL\n" + "-"*25)
            print("1: Análisis Interno Elemento")
            print("2: Ver Matrices y GDL")
            print("3: Resultados Locales (Apoyos Rotados)") # Opcion Nueva
            print("Enter: Salir")
            opt = input("Opción: ")
            if opt == '1': self._sub_interpolacion()
            elif opt == '2': self._sub_matrices()
            elif opt == '3': self._sub_resultados_locales() # Llamada Nueva
            else: break
    def _sub_resultados_locales(self):
        print("\n--- RESULTADOS EN EJES LOCALES (ROTADOS) ---")
        found = False
        
        # Iteramos nodos buscando angulos definidos previamente
        for i, ang in enumerate(self.data.angulos_nodos):
            if abs(ang) > 1e-9:
                found = True
                print("\n>> NODO {} (Ang: {}°)".format(i+1, ang))
                base = i * self.data.gdl_pn
                
                # 1. Desplazamientos Globales -> Locales
                # Tomamos la U_final (que ya es Global) y la rotamos al angulo del nodo
                ug = self.data.U_final[base]; vg = self.data.U_final[base+1]
                rad = math.radians(ang); co = math.cos(rad); si = math.sin(rad)
                
                up = ug*co + vg*si   # u' (paralelo al plano)
                vp = -ug*si + vg*co  # v' (normal al plano)
                print("   Despl: Dx'={:.3e}, Dy'={:.3e}".format(up, vp))
                
                # 2. Reacciones Globales -> Locales
                rg_x = self.data.R_final[base]; rg_y = self.data.R_final[base+1]
                
                rp_x = rg_x*co + rg_y*si   # Rx'
                rp_y = -rg_x*si + rg_y*co  # Ry'
                
                # Solo imprimir si hay reaccion significativa
                if abs(rp_x) > 1e-5 or abs(rp_y) > 1e-5:
                    print("   Reacc: Rx'={:.3f}, Ry'={:.3f}".format(rp_x, rp_y))
                else:
                    print("   Reacc: (Sin reaccion en este nodo)")

        if not found: print("No hay nodos con apoyos inclinados.")
    def _sub_interpolacion(self):
        try:
            elem_idx = IOHelper.input_num("Elemento ID: ", int) - 1
            info = self.data.datos_elems[elem_idx]
            t_elem = info[0] # 1:Bar, 2:Vig, 3:CST
            
            # --- CST ---
            if t_elem == 3:
                n = info[1:4]
                xp = IOHelper.input_num(" Coord Xp: "); yp = IOHelper.input_num(" Coord Yp: ")
                x = [self.data.coords[nid][0] for nid in n]; y = [self.data.coords[nid][1] for nid in n]
                det = x[0]*(y[1]-y[2]) + x[1]*(y[2]-y[0]) + x[2]*(y[0]-y[1])
                N = [((x[1]*y[2]-x[2]*y[1])+(y[1]-y[2])*xp+(x[2]-x[1])*yp)/det,
                     ((x[2]*y[0]-x[0]*y[2])+(y[2]-y[0])*xp+(x[0]-x[2])*yp)/det,
                     ((x[0]*y[1]-x[1]*y[0])+(y[0]-y[1])*xp+(x[1]-x[0])*yp)/det]
                
                u_vals = []
                for nid in n:
                    base = nid * self.data.gdl_pn
                    u_vals.append(self.data.U_final[base]); u_vals.append(self.data.U_final[base+1])

                ux = N[0]*u_vals[0] + N[1]*u_vals[2] + N[2]*u_vals[4]
                uy = N[0]*u_vals[1] + N[1]*u_vals[3] + N[2]*u_vals[5]
                print(" Despl P: Ux={:.3e}, Uy={:.3e}".format(ux, uy))
                
                data_mat = self.data.elem_store[elem_idx]
                if 'B' in data_mat:
                    eps = MathLib.mult_matriz_vector(data_mat['B'], u_vals)
                    el_a = info[7]; el_dt = info[8]
                    eps_m = [eps[0]-el_a*el_dt, eps[1]-el_a*el_dt, eps[2]]
                    Sig = MathLib.mult_matriz_vector(data_mat['D'], eps_m)
                    vm = math.sqrt(Sig[0]**2 - Sig[0]*Sig[1] + Sig[1]**2 + 3*Sig[2]**2)
                    print(" Sigma: Sx={:.3f}, Sy={:.3f}, Txy={:.3f}".format(Sig[0], Sig[1], Sig[2]))
                    print(" >> Von Mises: {:.3f}".format(vm))
            # --- LINEAL ---
            elif t_elem in [1, 2]:
                n1, n2 = info[1], info[2]
                x1, y1 = self.data.coords[n1]; x2, y2 = self.data.coords[n2]
                L = math.sqrt((x2-x1)**2 + (y2-y1)**2)
                dx = IOHelper.input_num(" Dist. desde N1 (L={:.2f}): ".format(L))
                xi = dx / L

                # Vector Local
                dofs_glo = []
                for nid in [n1, n2]:
                    b = nid*self.data.gdl_pn
                    for k in range(self.data.gdl_pn): dofs_glo.append(b+k)
                u_glo_vec = [self.data.U_final[i] for i in dofs_glo]
                
                T = self.data.elem_store[elem_idx]['T']
                u_loc = MathLib.mult_matriz_vector(T, u_glo_vec)
                
                if self.data.gdl_pn == 2:
                    u1=u_loc[0]; v1=u_loc[1]; u2=u_loc[2]; v2=u_loc[3]
                    th1=0.0; th2=0.0
                else:
                    u1=u_loc[0]; v1=u_loc[1]; th1=u_loc[2]
                    u2=u_loc[3]; v2=u_loc[4]; th2=u_loc[5]

                u_ax = u1*(1-xi) + u2*xi
                v_def = 0.0
                theta_z = 0.0 
                
                if t_elem == 1: 
                    v_def = v1*(1-xi) + v2*xi
                    theta_z = (v2 - v1) / L 
                elif t_elem == 2:
                    H1 = 1 - 3*xi**2 + 2*xi**3; H2 = L*(xi - 2*xi**2 + xi**3)
                    H3 = 3*xi**2 - 2*xi**3; H4 = L*(-xi**2 + xi**3)
                    v_def = H1*v1 + H2*th1 + H3*v2 + H4*th2
                    dH1 = -6*xi + 6*xi**2; dH2 = L*(1 - 4*xi + 3*xi**2)
                    dH3 = 6*xi - 6*xi**2;  dH4 = L*(-2*xi + 3*xi**2)
                    theta_z = (1.0/L) * (dH1*v1 + dH2*th1 + dH3*v2 + dH4*th2)

                c, s = (x2-x1)/L, (y2-y1)/L
                print("\n>>> RESULTADOS EN P(x={:.2f})".format(dx))
                print(" GLOBAL: Ux={:.3e}, Uy={:.3e}".format(u_ax*c - v_def*s, u_ax*s + v_def*c))
                print(" LOCAL:  u(ax)={:.3e}, v(flx)={:.3e}".format(u_ax, v_def))
                print(" GIRO:   theta={:.3e} rad".format(theta_z))
                
                # Esfuerzos (Corregidos con Termico)
                alpha_elem = info[7]; dT_prom = info[8]
                eps_mec = ((u2 - u1) / L) - (alpha_elem * dT_prom)
                P = (info[4] * info[5]) * eps_mec
                print(" Fuerza Axial P: {:.4f}".format(P))
                print(" Esfuerzo S: {:.4f}".format(P/info[5]))
                
                if t_elem == 2:
                    d1 = (-6+12*xi)/L**2; d2 = (-4+6*xi)/L
                    d3 = (6-12*xi)/L**2;  d4 = (-2+6*xi)/L
                    Mz = info[4]*info[6] * (d1*v1 + d2*th1 + d3*v2 + d4*th2)
                    V_cort = info[4]*info[6] * ( (12/L**3)*v1 + (6/L**2)*th1 - (12/L**3)*v2 + (6/L**2)*th2 )
                    print(" Momento M: {:.4f}".format(Mz))
                    print(" Cortante V: {:.4f}".format(V_cort))

        except Exception as e: print("Error Calc:", e)

    def _sub_matrices(self):
        print("\n" + "="*20)
        print("   VER MATRICES")
        print("="*20)
        print("1: ke Global (Todos)   2: k Local (Todos)")
        print("3: T Rotacion (Todos)  4: CST B, D (Todos)")
        print("5: K GLOBAL SISTEMA    6: K REDUCIDA")
        print("7: Mapa GDL            8: Chequeo Equilibrio")
        
        sel = input("Seleccione opcion: ")
        
        # --- OPCIONES 1 A 4: BUCLE PARA TODOS LOS ELEMENTOS ---
        if sel in ['1', '2', '3', '4']:
            # Forzamos la limpieza de memoria antes de entrar al bucle de matrices
            import gc
            gc.collect()
            
            for i, d in enumerate(self.data.elem_store):
                # Aseguramos que el ID sea entero para evitar errores de indice
                tipo_id = int(d['tipo'])
                nombres = ["", "Barra", "Viga", "CST"]
                tipo_nombre = nombres[tipo_id] if tipo_id < len(nombres) else "Desconocido"
                
                print("\n" + "="*40)
                # CAMBIO CRITICO: Usamos el operador % en lugar de .format()
                print(" ELEMENTO %d [%s]" % (i + 1, tipo_nombre))
                print("="*40)

                # Creamos una etiqueta simple para el titulo
                tag = "Elemento %d" % (i + 1)

                if sel == '1':
                    IOHelper.print_bloques(d['Ke'], "Ke Global - " + tag)
                
                elif sel == '2':
                    if 'K_loc' in d:
                        IOHelper.print_bloques(d['K_loc'], "k Local - " + tag)
                    else:
                        print("   [No posee matriz local]")
                
                elif sel == '3':
                    if 'T' in d:
                        IOHelper.print_bloques(d['T'], "Matriz T - " + tag)
                    else:
                        print("   [No utiliza rotacion]")
                
                elif sel == '4':
                    if tipo_id == 3:
                        # Usamos d.get() para evitar KeyErrors si la matriz no existe
                        IOHelper.print_bloques(d.get('B', []), "Matriz B - " + tag)
                        IOHelper.print_bloques(d.get('D', []), "Matriz D - " + tag)
                    else:
                        print("   [No es un CST (Tipo %d)]" % tipo_id)

                # Pausa para lectura
                if i < len(self.data.elem_store) - 1:
                    input("\n>>> [Enter] para siguiente...")
            
            print("\n--- Fin de la lista ---")
        
        elif sel == '5': IOHelper.print_bloques(self.data.K_glob, "K GLOBAL DEL SISTEMA", False)
        elif sel == '6':
            labs = []
            nombres = ["u","v","th"]
            for gdl in self.data.mapa_gdl:
                nid = (gdl // self.data.gdl_pn) + 1
                tipo = gdl % self.data.gdl_pn
                labs.append("{}{}".format(nombres[tipo], nid))
            IOHelper.print_sistema_visual(self.data.K_red, self.data.F_red, labs)
        elif sel == '7':
             print("Indice | Nodo | Dir | Estado")
             for i in range(self.data.ndof):
                 nid = (i // self.data.gdl_pn) + 1
                 d = ["X","Y","Mz"][i % self.data.gdl_pn]
                 st = "Libre" if self.data.Restr[i] == 0 else "Restr"
                 print(" {:>4}  |  N{:>2}  | {:>2}  | {}".format(i, nid, d, st))
        elif sel == '8':
            F_int = MathLib.mult_matriz_vector(self.data.K_glob, self.data.U_crudo)
            print("Desbalance (Residuo) > 1e-9:")
            for i in range(self.data.nn):
                base = i * self.data.gdl_pn
                errs = [F_int[base+k] - self.data.F_glob[base+k] for k in range(self.data.gdl_pn)]
                if any(abs(e)>1e-9 and self.data.Restr[base+k]==0 for k,e in enumerate(errs)):
                    txt = "N{}: ".format(i+1) + ", ".join(["{:.1e}".format(e) for e in errs])
                    print(txt)
            print("(Si no aparece nada, equilibrio OK)")

def main():
    app = EstructuraFEM()
    if app.modulo_geometria():
        app.modulo_condiciones_borde()
        if app.modulo_calculo():
            app.modulo_postproceso()
    print("Fin del programa.")

main()
