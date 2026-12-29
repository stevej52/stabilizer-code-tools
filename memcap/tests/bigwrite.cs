// Test child for run_capped: writes a large file in 4 MB chunks (file data goes through the
// system file cache, which is not charged to the job), then exits 0.
// Usage: bigwrite.exe <path> <megabytes>
using System;
using System.IO;

class BigWrite
{
    static int Main(string[] args)
    {
        string path = args[0];
        long mb = long.Parse(args[1]);
        byte[] buf = new byte[4 * 1024 * 1024];
        new Random(1).NextBytes(buf);
        using (var fs = new FileStream(path, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20))
        {
            for (long done = 0; done < mb; done += 4)
                fs.Write(buf, 0, buf.Length);
        }
        Console.WriteLine("csharp WROTE " + new FileInfo(path).Length / (1024 * 1024) + " MB");
        return 0;
    }
}
