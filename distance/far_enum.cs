// far_enum: the counting part of far_distance.py (see there for what it proves).
// Reads one job: a set E of "a" qubits, on which every Pauli pattern of weight 1..u is tried. Each pattern fixes
// the rest of the string (on the other qubits, at most 64 of them) up to a small list of "kernel" strings.
// Reports every string whose total weight is at most t, and how many patterns were tried.
//   far_enum.exe <job file> <out file> <threads>
// Job file: first line "a u t q kdim"; then 2a lines "cx cz d" (for qubit i of E: its X line, then its Z line:
// what the string does on the other qubits, and a q-bit tag that must cancel to zero for the pattern to be
// possible at all); then kdim lines "cx cz" (a basis of the kernel).
// Out file: "count <patterns tried>", "time <wall ms> <cpu ms>", "w <weight> <strings found>" for each weight,
// then one line "weight|path|cx|cz" for each string found (path = the pattern on E: 3*qubit + 0/1/2 for X/Z/Y).
// Work is shared out by hand: one task for each pair of first qubits, biggest tasks first, each thread takes the
// next task when it is free (the built-in Parallel.For handed out uneven chunks).
// Build: C:\Windows\Microsoft.NET\Framework64\v4.0.30319\csc.exe /nologo /optimize+ /unsafe /platform:x64 far_enum.cs
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Text;
using System.Threading;

unsafe class FarEnum
{
    static int a, u, t, q, kdim, kcount;
    static ulong[] TX, TZ; static uint[] TD;      // three per qubit of E: X, Z, Y
    static ulong[] KX, KZ;                        // every kernel string (index 0 is the empty one)
    static ulong* PX; static ulong* PZ; static uint* PD;
    static long[] byWeight; static List<string> finds = new List<string>(); static object lk = new object();
    static int[] jobI0, jobI1; static long[] jobCount; static int nextJob; static string failure;
    const int CAP = 3000000;

    static int Pop(ulong v)
    {
        v = v - ((v >> 1) & 0x5555555555555555UL);
        v = (v & 0x3333333333333333UL) + ((v >> 2) & 0x3333333333333333UL);
        v = (v + (v >> 4)) & 0x0F0F0F0F0F0F0F0FUL;
        return (int)((v * 0x0101010101010101UL) >> 56);
    }

    static void Record(int depth, int* path, ulong x, ulong z, int w)
    {
        var sb = new StringBuilder();
        sb.Append(w).Append('|');
        for (int i = 0; i < depth; i++) { if (i > 0) sb.Append(','); sb.Append(path[i]); }
        sb.Append('|').Append(x).Append('|').Append(z);
        lock (lk) { byWeight[w]++; if (finds.Count < CAP) finds.Add(sb.ToString()); }
    }

    // a node: "depth" qubits of E chosen (listed in path), rest of the string is (x,z) up to the kernel
    static void Eval(int depth, int* path, ulong x, ulong z)
    {
        int lim = t - depth;
        if (lim < 0) return;
        for (int k = 0; k < kcount; k++)
        {
            ulong xx = x ^ KX[k], zz = z ^ KZ[k];
            int w = Pop(xx | zz);
            if (w <= lim && (depth > 0 || k > 0)) Record(depth, path, xx, zz, depth + w);
        }
    }

    // tries every way to add qubits "start".."a-1" of E to a pattern that already has "depth" qubits (depth < u)
    static long Rec(int start, int depth, int* path, ulong cx, ulong cz, uint d, ulong* tx, ulong* tz, uint* td)
    {
        long cnt = 0; int nd = depth + 1;
        if (nd == u)
        {
            int lim = t - nd, end = 3 * a;
            if (kcount == 1)
            {
                for (int e = 3 * start; e < end; e++)
                {
                    if (d != td[e]) continue;
                    ulong v = (cx ^ tx[e]) | (cz ^ tz[e]);
                    v = v - ((v >> 1) & 0x5555555555555555UL);
                    v = (v & 0x3333333333333333UL) + ((v >> 2) & 0x3333333333333333UL);
                    v = (v + (v >> 4)) & 0x0F0F0F0F0F0F0F0FUL;
                    int w = (int)((v * 0x0101010101010101UL) >> 56);
                    if (w <= lim) { path[depth] = e; Record(nd, path, cx ^ tx[e], cz ^ tz[e], nd + w); }
                }
            }
            else
            {
                for (int e = 3 * start; e < end; e++)
                {
                    if (d != td[e]) continue;
                    path[depth] = e; Eval(nd, path, cx ^ tx[e], cz ^ tz[e]);
                }
            }
            return 3L * (a - start);
        }
        for (int e = 3 * start; e < 3 * a; e++)
        {
            uint d2 = d ^ td[e]; ulong x = cx ^ tx[e], z = cz ^ tz[e];
            path[depth] = e; cnt++;
            if (d2 == 0) Eval(nd, path, x, z);
            cnt += Rec(e / 3 + 1, nd, path, x, z, d2, tx, tz, td);
        }
        return cnt;
    }

    static void Worker()
    {
        try
        {
            ulong* tx = PX; ulong* tz = PZ; uint* td = PD;
            int* path = stackalloc int[u + 2];
            while (true)
            {
                int ji = Interlocked.Increment(ref nextJob) - 1;
                if (ji >= jobI0.Length) break;
                int i0 = jobI0[ji], i1 = jobI1[ji]; long cnt = 0;
                for (int e0 = 3 * i0; e0 < 3 * i0 + 3; e0++) for (int e1 = 3 * i1; e1 < 3 * i1 + 3; e1++)
                {
                    uint d = td[e0] ^ td[e1]; ulong x = tx[e0] ^ tx[e1], z = tz[e0] ^ tz[e1];
                    path[0] = e0; path[1] = e1; cnt++;
                    if (d == 0) Eval(2, path, x, z);
                    if (u >= 3) cnt += Rec(i1 + 1, 2, path, x, z, d, tx, tz, td);
                }
                jobCount[ji] = cnt;
            }
        }
        catch (Exception ex) { lock (lk) { failure = ex.ToString(); } }
    }

    static int Main(string[] args)
    {
        try { Process.GetCurrentProcess().PriorityClass = ProcessPriorityClass.BelowNormal; } catch { }
        var clock = Stopwatch.StartNew();
        string[] L = File.ReadAllLines(args[0]);
        int threads = int.Parse(args[2]);
        string[] h = L[0].Split(' ');
        a = int.Parse(h[0]); u = int.Parse(h[1]); t = int.Parse(h[2]); q = int.Parse(h[3]); kdim = int.Parse(h[4]);
        if (L.Length < 1 + 2 * a + kdim || q > 32 || kdim > 24 || a < 1 || u < 0 || t < 0) { Console.Error.WriteLine("far_enum: bad job file"); return 3; }
        TX = new ulong[3 * a]; TZ = new ulong[3 * a]; TD = new uint[3 * a];
        for (int i = 0; i < a; i++)
        {
            for (int c = 0; c < 2; c++)
            {
                string[] p = L[1 + 2 * i + c].Split(' ');
                TX[3 * i + c] = ulong.Parse(p[0], CultureInfo.InvariantCulture);
                TZ[3 * i + c] = ulong.Parse(p[1], CultureInfo.InvariantCulture);
                TD[3 * i + c] = uint.Parse(p[2], CultureInfo.InvariantCulture);
            }
            TX[3 * i + 2] = TX[3 * i] ^ TX[3 * i + 1]; TZ[3 * i + 2] = TZ[3 * i] ^ TZ[3 * i + 1]; TD[3 * i + 2] = TD[3 * i] ^ TD[3 * i + 1];
        }
        kcount = 1 << kdim; KX = new ulong[kcount]; KZ = new ulong[kcount];
        for (int j = 0; j < kdim; j++)
        {
            string[] p = L[1 + 2 * a + j].Split(' ');
            ulong bx = ulong.Parse(p[0], CultureInfo.InvariantCulture), bz = ulong.Parse(p[1], CultureInfo.InvariantCulture);
            for (int k = 0; k < (1 << j); k++) { KX[k | (1 << j)] = KX[k] ^ bx; KZ[k | (1 << j)] = KZ[k] ^ bz; }
        }
        byWeight = new long[t + 2];
        long total = 0;
        fixed (ulong* tx0 = TX, tz0 = TZ) fixed (uint* td0 = TD)
        {
            PX = tx0; PZ = tz0; PD = td0;
            int* p0 = stackalloc int[4];
            Eval(0, p0, 0UL, 0UL);                                  // the kernel strings alone
            if (u >= 1)
            {
                for (int e = 0; e < 3 * a; e++) { p0[0] = e; total++; if (TD[e] == 0) Eval(1, p0, TX[e], TZ[e]); }
            }
            if (u >= 2)
            {
                int nj = a * (a - 1) / 2, c = 0;
                jobI0 = new int[nj]; jobI1 = new int[nj]; jobCount = new long[nj];
                for (int i1 = 1; i1 < a; i1++) for (int i0 = 0; i0 < i1; i0++) { jobI0[c] = i0; jobI1[c] = i1; c++; }   // small i1 = big task
                nextJob = 0;
                var pool = new List<Thread>();
                for (int th = 0; th < Math.Max(1, Math.Min(threads, nj)); th++) { var w = new Thread(Worker, 4 * 1024 * 1024); pool.Add(w); w.Start(); }
                foreach (var w in pool) w.Join();
                if (failure != null) { Console.Error.WriteLine("far_enum: " + failure); return 4; }
                foreach (long s in jobCount) total += s;
            }
        }
        double cpu = Process.GetCurrentProcess().TotalProcessorTime.TotalMilliseconds;
        using (var w = new StreamWriter(args[1], false, new UTF8Encoding(false)))
        {
            w.WriteLine("count " + total);
            w.WriteLine("time " + clock.ElapsedMilliseconds + " " + (long)cpu);
            for (int i = 0; i <= t; i++) w.WriteLine("w " + i + " " + byWeight[i]);
            foreach (string s in finds) w.WriteLine(s);
        }
        return 0;
    }
}
