//! Structures for storing DNA and protein sequences and methods for
//! manipulation and analysis.
const std = @import("std");
const Io = std.Io;

const geneticCode = std.StaticStringMap(u8).initComptime([_]struct { []const u8, u8 }{
    .{ "TTT", 'F' }, .{ "TTC", 'F' }, .{ "TTG", 'L' }, .{ "TTA", 'L' },
    .{ "CTT", 'L' }, .{ "CTC", 'L' }, .{ "CTA", 'L' }, .{ "CTG", 'L' },
    .{ "ATT", 'I' }, .{ "ATC", 'I' }, .{ "ATA", 'I' }, .{ "ATG", 'M' },
    .{ "GTT", 'V' }, .{ "GTC", 'V' }, .{ "GTA", 'V' }, .{ "GTG", 'V' },
    .{ "TCT", 'S' }, .{ "TCC", 'S' }, .{ "TCA", 'S' }, .{ "TCG", 'S' },
    .{ "CCT", 'P' }, .{ "CCC", 'P' }, .{ "CCA", 'P' }, .{ "CCG", 'P' },
    .{ "ACT", 'T' }, .{ "ACC", 'T' }, .{ "ACA", 'T' }, .{ "ACG", 'T' },
    .{ "GCT", 'A' }, .{ "GCC", 'A' }, .{ "GCA", 'A' }, .{ "GCG", 'A' },
    .{ "TAT", 'Y' }, .{ "TAC", 'Y' }, .{ "TAA", '*' }, .{ "TAG", '*' },
    .{ "CAT", 'H' }, .{ "CAC", 'H' }, .{ "CAA", 'Q' }, .{ "CAG", 'Q' },
    .{ "AAT", 'N' }, .{ "AAC", 'N' }, .{ "AAA", 'K' }, .{ "AAG", 'K' },
    .{ "GAT", 'D' }, .{ "GAC", 'D' }, .{ "GAA", 'E' }, .{ "GAG", 'E' },
    .{ "TGT", 'C' }, .{ "TGC", 'C' }, .{ "TGA", '*' }, .{ "TGG", 'W' },
    .{ "CGT", 'R' }, .{ "CGC", 'R' }, .{ "CGA", 'R' }, .{ "CGG", 'R' },
    .{ "AGT", 'S' }, .{ "AGC", 'S' }, .{ "AGA", 'R' }, .{ "AGG", 'R' },
    .{ "GGT", 'G' }, .{ "GGC", 'G' }, .{ "GGA", 'G' }, .{ "GGG", 'G' },
});

pub const readingframe = enum { fwd1, fwd2, fwd3, rev1, rev2, rev3 };

/// A structure for storing DNA information.
pub const DNA = struct {
    header: []const u8,
    sequence: []const u8,
    complement: []const u8,
    translation: ?[6][]u8 = null,

    pub fn init(allocator: std.mem.Allocator, header: []const u8, sequence: []const u8) !DNA {
        const h = try allocator.dupe(u8, header);
        errdefer allocator.free(h);

        const s = try allocator.dupe(u8, sequence);
        errdefer allocator.free(s);

        return .{
            .header = h,
            .sequence = s,
            .complement = try DNA.reverseComplement(allocator, sequence),
        };
    }

    pub fn deinit(self: DNA, allocator: std.mem.Allocator) void {
        if (self.translation) |value| {
            for (0..6) |t| {
                allocator.free(value[t]);
            }
        }
        allocator.free(self.complement);
        allocator.free(self.sequence);
        allocator.free(self.header);
    }

    pub fn ligate(first: *DNA, second: *DNA, allocator: std.mem.Allocator) !DNA {
        const combined_header = try std.fmt.allocPrint(allocator, "{s}_+_{s}", .{ first.header, second.header });
        defer allocator.free(combined_header);
        const combined_sequence = try std.fmt.allocPrint(allocator, "{s}{s}", .{ first.sequence, second.sequence });
        defer allocator.free(combined_sequence);

        return DNA.init(allocator, combined_header, combined_sequence);
    }

    pub fn mapDNA(self: *DNA, allocator: std.mem.Allocator, writer: *Io.Writer, frame: readingframe) !void {
        const frameInt = @backingInt(frame);

        const ruler = "----:----|----:----|----:----|----:----|----:----|----:----|";
        if (self.translation) |value| {
            _ = value;
        } else {
            self.translation = try self.translate(allocator);
        }
        var selectedFrame: []u8 = undefined;
        if (self.translation) |value| {
            selectedFrame = value[frameInt]; // selects the []u8
        } else {
            unreachable;
        }
        var aminoacids = std.ArrayList(u8).empty;
        defer aminoacids.deinit(allocator);
        switch (frame) {
            .fwd1 => {
                for (selectedFrame) |aa| {
                    try aminoacids.append(allocator, aa);
                    try aminoacids.append(allocator, ' ');
                    try aminoacids.append(allocator, ' ');
                }
            },
            .fwd2 => {
                for (selectedFrame) |aa| {
                    try aminoacids.append(allocator, ' ');
                    try aminoacids.append(allocator, aa);
                    try aminoacids.append(allocator, ' ');
                }
            },
            .fwd3 => {
                for (selectedFrame) |aa| {
                    try aminoacids.append(allocator, ' ');
                    try aminoacids.append(allocator, ' ');
                    try aminoacids.append(allocator, aa);
                }
            },
            else => {
                std.debug.print("Reverse frames not yet implemented in mapDNA().\n", .{});
                return;
            },
        }

        // Reverse complement in 3' to 5' direction
        const backwards = try threeToFive(allocator, self.complement);
        defer allocator.free(backwards);

        var index: usize = 0;
        try writer.print(">{s}\nReading Frame: {s}\n", .{ self.header, @tagName(frame) });

        if (self.sequence.len > 60) {
            while (index < self.sequence.len - 60) : (index += 60) {
                try writer.print("{s}\n", .{self.sequence[index .. index + 60]});
                try writer.print("{s} {d:>5}\n", .{ ruler, index + 60 });
                try writer.print("{s}\n", .{backwards[index .. index + 60]});
                try writer.print("{s}\n", .{aminoacids.items[index .. index + 60]});
                try writer.print("\n", .{});
            }
        }

        const leftover = self.sequence.len - index;

        try writer.print("{s}\n", .{self.sequence[index..]});
        try writer.print("{s} {d:>5}\n", .{ ruler[0..leftover], index + leftover });
        try writer.print("{s}\n", .{backwards[index..]});
        try writer.print("{s}\n", .{aminoacids.items[index..]});
        try writer.print("\n\n", .{});
        try writer.flush();
    }

    pub fn addTranslation(self: *DNA, allocator: std.mem.Allocator) !void {
        self.translation = try self.translate(allocator);
    }

    pub fn printOrfs(self: *DNA, writer: *Io.Writer, cutoff: ?usize) !void {
        var filter: usize = undefined;
        if (cutoff) |value| {
            filter = value;
        } else {
            filter = 0;
        }
        if (self.translation == null) {
            std.log.info("Sequence '{s}' does not contain translations. Exiting 'printOrfs'\n", .{self.header});
            return;
        }

        var seq: []u8 = undefined;

        try writer.print("Potential ORFs larger than {d} amino acids:\n", .{filter});
        if (self.translation) |value| {
            for (0..6) |i| {
                seq = value[i];
                const frame: readingframe = @fromBackingInt(@intCast(i));
                var orfs = std.mem.tokenizeScalar(u8, seq, '*');
                while (true) {
                    if (orfs.next()) |orf| {
                        if (orf.len > filter) {
                            try writer.print("{s}: {s} {d}\n", .{ @tagName(frame), orf, orf.len });
                        }
                    } else {
                        break;
                    }
                }
            }
            try writer.print("\n", .{});
            try writer.flush();
        }
    }

    fn reverseComplement(allocator: std.mem.Allocator, forward: []const u8) ![]const u8 {
        var revcomp = try allocator.alloc(u8, forward.len);
        var i = forward.len;
        while (i > 0) : (i -= 1) {
            var newchar: u8 = undefined;
            switch (forward[i - 1]) {
                'A' => newchar = 'T',
                'C' => newchar = 'G',
                'G' => newchar = 'C',
                'T' => newchar = 'A',
                else => newchar = '?',
            }
            revcomp[forward.len - i] = newchar;
        }
        return revcomp;
    }

    fn threeToFive(allocator: std.mem.Allocator, sequence: []const u8) ![]u8 {
        var backwards = try allocator.alloc(u8, sequence.len);
        errdefer allocator.free(backwards);
        var i = sequence.len;
        while (i > 0) : (i -= 1) {
            backwards[sequence.len - i] = sequence[i - 1];
        }

        return backwards;
    }

    pub fn format(self: DNA, writer: *Io.Writer) !void {
        const bp = self.sequence.len;
        try writer.print(">{s}|{d}bp\n", .{ self.header, bp });
        var lineIndex: usize = 0;
        while (lineIndex + 60 < self.sequence.len) : (lineIndex += 60) {
            try writer.print("{s}\n", .{self.sequence[lineIndex .. lineIndex + 60]});
        }
        try writer.print("{s}\n", .{self.sequence[lineIndex..]});
    }

    fn translate(self: DNA, allocator: std.mem.Allocator) ![6][]u8 {
        var accumulator: [6][]u8 = undefined;
        var j: usize = 0;

        while (j < 3) : (j += 1) {
            var aminoacids = std.ArrayList(u8).empty;
            defer aminoacids.deinit(allocator);

            var index: usize = 0 + j;
            while (index < self.sequence.len - 2) : (index += 3) {
                const codon = self.sequence[index .. index + 3];
                const aminoacid = geneticCode.get(codon) orelse 'X';
                try aminoacids.append(allocator, aminoacid);
            }
            accumulator[j] = try aminoacids.toOwnedSlice(allocator);
        }
        while (j < 6) : (j += 1) {
            var aminoacids = std.ArrayList(u8).empty;
            defer aminoacids.deinit(allocator);

            var index: usize = j - 3;
            while (index < self.complement.len - 2) : (index += 3) {
                const codon = self.complement[index .. index + 3];
                const aminoacid = geneticCode.get(codon) orelse 'X';
                try aminoacids.append(allocator, aminoacid);
            }
            accumulator[j] = try aminoacids.toOwnedSlice(allocator);
        }
        return accumulator;
    }

    pub fn validateDNA(self: DNA) bool {
        const VSize = std.simd.suggestVectorLength(u8).?;
        const Vector = @Vector(VSize, u8);
        const Bitmask = @Int(.unsigned, VSize);

        const adenines: Vector = @splat('A');
        const cytosines: Vector = @splat('C');
        const guanines: Vector = @splat('G');
        const thymidines: Vector = @splat('T');

        var i: usize = 0;
        // 1. SIMD LOOP
        while (i + VSize <= self.sequence.len) : (i += VSize) {
            const v: Vector = self.sequence[i..][0..VSize].*;
            const a = v == adenines;
            const c = v == cytosines;
            const g = v == guanines;
            const t = v == thymidines;

            const maskA: Bitmask = @bitCast(a);
            const maskC: Bitmask = @bitCast(c);
            const maskG: Bitmask = @bitCast(g);
            const maskT: Bitmask = @bitCast(t);

            const total = @popCount(maskA) + @popCount(maskC) + @popCount(maskG) + @popCount(maskT);
            if (total != 32) return false;
        }
        // process remaining bytes
        while (i < self.sequence.len) : (i += 1) {
            const a = self.sequence[i] == 'A';
            const c = self.sequence[i] == 'C';
            const g = self.sequence[i] == 'G';
            const t = self.sequence[i] == 'T';
            if (!(a or c or g or t)) {
                return false;
            }
        }
        return true;
    }
};

/// Creates DNA structures from fasta formatted sequence files.
///
/// This function parses fasta files, creates DNA structures, and places them
/// into a queue.
///
/// # Parameters
/// - `io`: Io instance for async
/// - `queue`: - Io.Queue(DNA)
/// - `file`: - Io.File with fasta formatted DNA sequences
///
/// # Example
/// ```zig
/// var queue: std.Io.Queue(seq.DNA) = .init(&.{});
/// var producer_task = try init.io.concurrent(seq.parseDNAfasta, .{ init.io, init.gpa, &queue, file });
/// defer producer_task.cancel(init.io) catch {};
/// while (true) {
///     var myDNA = queue.getOne(init.io) catch |err| switch (err) {
///     error.Closed => break,
///     error.Canceled => return,
///     };
/// ...
///}
///```
pub fn parseDNAfasta(io: Io, allocator: std.mem.Allocator, queue: *Io.Queue(DNA), file: Io.File) !void {
    const state = enum { inHeader, inSequence };
    var myState: ?state = null;

    var header = std.ArrayList(u8).empty;
    defer header.deinit(allocator);

    var sequence = std.ArrayList(u8).empty;
    defer sequence.deinit(allocator);

    defer queue.close(io);
    var buf: [1024]u8 = undefined;
    while (true) {
        const n = file.readStreaming(io, &.{&buf}) catch |err| {
            if (err == error.EndOfStream) break;
            return err;
        };
        if (n == 0) {
            if (header.items.len == 0) return;
            break;
        }
        var i: u16 = 0;
        while (i < n) : (i += 1) {
            if (myState) |s| {
                switch (s) {
                    .inHeader => {
                        if (buf[i] == '\n') {
                            myState = state.inSequence;
                            continue;
                        }
                        try header.append(allocator, buf[i]);
                    },
                    .inSequence => {
                        if (buf[i] == '>') {
                            const d: DNA = try .init(allocator, header.items, sequence.items);
                            try queue.putOne(io, d);
                            sequence.clearRetainingCapacity();
                            header.clearRetainingCapacity();
                            myState = state.inHeader;
                            continue;
                        }
                        if (buf[i] != '\n') {
                            try sequence.append(allocator, std.ascii.toUpper(buf[i]));
                        }
                    },
                }
            } else {
                if (buf[i] == '>') {
                    myState = state.inHeader;
                    continue;
                }
            }
        }
    }
    const d = try DNA.init(allocator, header.items, sequence.items);
    try queue.putOne(io, d);
}

/// Creates one DNA structure from a fasta formatted sequence file.
///
/// This function opens a fast formatted DNA sequence file, and returns a single DNA struct.
/// If more than one sequence is present, other sequences are ignored.
///
/// # Parameters
/// - `io`: Io instance for async
/// - `allocator`: the allocator used in DNA.init
/// - `filepath`: path to the fasta file
///
/// # Example
/// ```zig
/// pub fn main(init: std.process.Init) !void {
///     io = init.io;
///     allocator = init.gpa;
///
///     const args = try init.minimal.args.toSlice(init.arena.allocator());
///     if (args.len != 2) {
///        std.debug.print("Usage: {s} <filename.fa>\n", .{args[0]});
///        return;
///    }
///
///    const filepath = args[1];
///    var dna = try seq.parseSingleDNAFasta(io, allocator, filepath);
///    try dna.addTranslation(allocator);
///
///}
///```
pub fn parseSingleDNAFasta(io: Io, allocator: std.mem.Allocator, filepath: []const u8) !DNA {
    const file = try std.Io.Dir.cwd().openFile(io, filepath, .{});
    defer file.close(io);

    const state = enum { inHeader, inSequence };
    var myState: ?state = null;

    var header = std.ArrayList(u8).empty;
    defer header.deinit(allocator);
    var sequence = std.ArrayList(u8).empty;
    defer sequence.deinit(allocator);

    var buf: [1024]u8 = undefined;

    while (true) {
        const n = file.readStreaming(io, &.{&buf}) catch |err| {
            if (err == error.EndOfStream) break;
            return err;
        };
        if (n == 0) {
            if (header.items.len == 0) break;
            break;
        }
        var i: u16 = 0;
        while (i < n) : (i += 1) {
            if (myState) |s| {
                switch (s) {
                    .inHeader => {
                        if (buf[i] == '\n') {
                            myState = state.inSequence;
                            continue;
                        }
                        try header.append(allocator, buf[i]);
                    },
                    .inSequence => {
                        if (buf[i] == '>') { // if a second sequence begins, just return the first one
                            return try DNA.init(allocator, header.items, sequence.items);
                        }
                        if (buf[i] != '\n') {
                            try sequence.append(allocator, std.ascii.toUpper(buf[i]));
                        }
                    },
                }
            } else { // Find the first header, when state == null
                if (buf[i] == '>') {
                    myState = state.inHeader;
                    continue;
                }
            }
        }
    }
    return try DNA.init(allocator, header.items, sequence.items);
}

/// A structure for storing protein information.
pub const Protein = struct {
    header: []const u8,
    sequence: []const u8,
    mass: f32,

    pub fn init(allocator: std.mem.Allocator, header: []const u8, sequence: []const u8) !Protein {
        const h = try allocator.dupe(u8, header);
        errdefer allocator.free(h);

        const s = try allocator.dupe(u8, sequence);
        errdefer allocator.free(s);

        return .{
            .header = h,
            .sequence = s,
            .mass = calculateMass(sequence),
        };
    }

    pub fn deinit(self: Protein, allocator: std.mem.Allocator) void {
        allocator.free(self.sequence);
        allocator.free(self.header);
    }

    fn calculateMass(sequence: []const u8) f32 {
        var mass: f32 = 18.0;
        for (sequence) |aa| {
            const k = std.meta.stringToEnum(AminoAcid, &[_]u8{aa});
            if (k) |key| {
                mass += massMap.get(key);
            } else if (aa == '*') {
                return mass / 1000; // stop codon, we are done
            } else {
                return 0.0; // something went wrong
            }
        }

        return mass / 1000;
    }
    pub fn format(self: Protein, writer: *Io.Writer) !void {
        try writer.print(">{s}|{d:.2}kDa\n", .{ self.header, self.mass });
        var lineIndex: usize = 0;
        while (lineIndex + 60 < self.sequence.len) : (lineIndex += 60) {
            try writer.print("{s}\n", .{self.sequence[lineIndex .. lineIndex + 60]});
        }
        try writer.print("{s}\n", .{self.sequence[lineIndex..]});
    }
};

const AminoAcid = enum {
    A,
    C,
    D,
    E,
    F,
    G,
    H,
    I,
    K,
    L,
    M,
    N,
    P,
    Q,
    R,
    S,
    T,
    V,
    W,
    Y,
};

const massMap: std.EnumArray(AminoAcid, f32) = .init(.{
    .A = 71.07855,
    .C = 103.14464,
    .D = 115.08826,
    .E = 129.11504,
    .F = 147.17571,
    .G = 57.05177,
    .H = 137.14062,
    .I = 113.15890,
    .K = 128.17358,
    .L = 113.15890,
    .M = 131.19820,
    .N = 114.10354,
    .P = 97.11623,
    .Q = 128.13032,
    .R = 156.18707,
    .S = 87.07796,
    .T = 101.10474,
    .V = 99.13211,
    .W = 186.21220,
    .Y = 163.17512,
});

/// Creates Protein structs from fasta formatted sequence files.
///
/// This function parses fasta files, creates Protein structs, and places them
/// into a queue.
///
/// # Parameters
/// - `io`: Io instance for async
/// - `queue`: - Io.Queue(Protein)
/// - `file`: - Io.File with fasta formatted DNA sequences
///
/// # Example
/// ```zig
/// var queue: std.Io.Queue(fasta.Protein) = .init(&.{});
/// var producer_task = try init.io.concurrent(fasta.parseProtein, .{ init.io, init.gpa, &queue, file });
/// defer producer_task.cancel(init.io) catch {};
/// while (true) {
///     var myProtein = queue.getOne(init.io) catch |err| switch (err) {
///     error.Closed => break,
///     error.Canceled => return,
///     };
///     defer myProtein.deinit(init.gpa);
///     ...
///}
///```
pub fn parseProtein(io: Io, allocator: std.mem.Allocator, queue: *Io.Queue(Protein), file: Io.File) !void {
    const state = enum { inHeader, inSequence };
    var myState: ?state = null;

    var header = std.ArrayList(u8).empty;
    defer header.deinit(allocator);

    var sequence = std.ArrayList(u8).empty;
    defer sequence.deinit(allocator);

    defer queue.close(io);
    var buf: [64]u8 = undefined;
    while (true) {
        const n = file.readStreaming(io, &.{&buf}) catch |err| {
            if (err == error.EndOfStream) break;
            return err;
        };
        if (n == 0) {
            if (header.items.len == 0) return;
            break;
        }
        var i: u16 = 0;
        while (i < n) : (i += 1) {
            if (myState) |s| {
                switch (s) {
                    .inHeader => {
                        if (buf[i] == '\n') {
                            myState = state.inSequence;
                            continue;
                        }
                        try header.append(allocator, buf[i]);
                    },
                    .inSequence => {
                        if (buf[i] == '>') {
                            const p: Protein = try .init(allocator, header.items, sequence.items);
                            errdefer p.deinit(allocator);
                            try queue.putOne(io, p);
                            sequence.clearRetainingCapacity();
                            header.clearRetainingCapacity();
                            myState = state.inHeader;
                            continue;
                        }
                        if (buf[i] != '\n') {
                            try sequence.append(allocator, std.ascii.toUpper(buf[i]));
                        }
                    },
                }
            } else {
                if (buf[i] == '>') {
                    myState = state.inHeader;
                    continue;
                }
            }
        }
    }
    const p = try Protein.init(allocator, header.items, sequence.items);
    errdefer p.deinit(allocator);
    try queue.putOne(io, p);
}

pub fn countSequencesFasta(io: std.Io, filename: []const u8) !u16 {
    const file = try std.Io.Dir.cwd().openFile(io, filename, .{});
    defer file.close(io);

    var count: u16 = 0;
    var buffer: [1024 * 16]u8 = undefined;
    var file_reader = file.reader(io, &buffer);

    // throw away the blank one at the start
    //    std.debug.print("{?s}\n", .{try file_reader.interface.takeDelimiter('>')});
    _ = try file_reader.interface.takeDelimiter('>');
    while (try file_reader.interface.takeDelimiter('>')) |_| {
        count += 1;
    }

    return count;
}
