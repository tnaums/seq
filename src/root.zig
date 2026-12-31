//! Structures for storing DNA and protein sequences and methods for
//! manipulation and analysis.
const std = @import("std");
const Io = std.Io;

pub const DNAError = error{
    IncorrectBase,
};

pub const ProteinError = error{
    IncorrectAminoAcid,
};

/// Defines the 20 amino acids as u5 values.
/// Letter 'X' is mapped to 20 and used to indicate STOP.
pub const AminoAcids = enum(u5) {
    A, //0b0_00_00,  0
    C, //0b0_00_01,  1
    D, //0b0_00_10,  2
    E, //0b0_00_11,  3
    F, //0b0_01_00,  4
    G, //0b0_01_01,  5
    H, //0b0_01_10,  6
    I, //0b0_01_11,  7
    K, //0b0_10_00,  8
    L, //0b0_10_01,  9
    M, //0b0_10_10, 10
    N, //0b0_10_11, 11
    P, //0b0_11_00, 12
    Q, //0b0_11_01, 13
    R, //0b0_11_10, 14
    S, //0b0_11_11, 15
    T, //0b1_00_00, 16
    V, //0b1_00_01, 17
    W, //0b1_00_10, 18
    Y, //0b1_00_11, 19
    X, //0b1_01_00, 20 STOP
};

/// Defines the 64 DNA codons.
pub const Codons = enum(u6) {
    AAA, //0b00_00_00,  0
    AAT, //0b00_00_01,  1
    AAC, //0b00_00_10,  2
    AAG, //0b00_00_11,  3
    ATA, //0b00_01_00,  4
    ATT, //0b00_01_01,  5
    ATC, //0b00_01_10,  6
    ATG, //0b00_01_11,  7
    ACA, //0b00_10_00,  8
    ACT, //0b00_10_01,  9
    ACC, //0b00_10_10, 10
    ACG, //0b00_10_11, 11
    AGA, //0b00_11_00, 12
    AGT, //0b00_11_01, 13
    AGC, //0b00_11_10, 14
    AGG, //0b00_11_11, 15
    TAA, //0b01_00_00, 16
    TAT, //0b01_00_01, 17
    TAC, //0b01_00_10, 18
    TAG, //0b01_00_11, 19
    TTA, //0b01_01_00, 20
    TTT, //0b01_01_01, 21
    TTC, //0b01_01_10, 22
    TTG, //0b01_01_11, 23
    TCA, //0b01_10_00, 24
    TCT, //0b01_10_01, 25
    TCC, //0b01_10_10, 26
    TCG, //0b01_10_11, 27
    TGA, //0b01_11_00, 28
    TGT, //0b01_11_01, 29
    TGC, //0b01_11_10, 30
    TGG, //0b01_11_11, 31
    CAA, //0b10_00_00, 32
    CAT, //0b10_00_01, 33
    CAC, //0b10_00_10, 34
    CAG, //0b10_00_11, 35
    CTA, //0b10_01_00, 36
    CTT, //0b10_01_01, 37
    CTC, //0b10_01_10, 38
    CTG, //0b10_01_11, 39
    CCA, //0b10_10_00, 40
    CCT, //0b10_10_01, 41
    CCC, //0b10_10_10, 42
    CCG, //0b10_10_11, 43
    CGA, //0b10_11_00, 44
    CGT, //0b10_11_01, 45
    CGC, //0b10_11_10, 46
    CGG, //0b10_11_11, 47
    GAA, //0b11_00_00, 48
    GAT, //0b11_00_01, 49
    GAC, //0b11_00_10, 50
    GAG, //0b11_00_11, 51
    GTA, //0b11_01_00, 52
    GTT, //0b11_01_01, 53
    GTC, //0b11_01_10, 54
    GTG, //0b11_01_11, 55
    GCA, //0b11_10_00, 56
    GCT, //0b11_10_01, 57
    GCC, //0b11_10_10, 58
    GCG, //0b11_10_11, 59
    GGA, //0b11_11_00, 60
    GGT, //0b11_11_01, 61
    GGC, //0b11_11_10, 62
    GGG, //0b11_11_11, 63
};

/// Map Codons to amino acids.
pub const geneticCode: std.EnumArray(Codons, u5) = .init(.{
    .AAA = 0b0_10_00, //'K'
    .AAT = 0b0_10_11, //'N'
    .AAC = 0b0_10_11, //'N'
    .AAG = 0b0_10_00, //'K'
    .ATA = 0b0_01_11, //'I'
    .ATT = 0b0_01_11, //'I'
    .ATC = 0b0_01_11, //'I'
    .ATG = 0b0_10_10, //'M'
    .ACA = 0b1_00_00, //'T'
    .ACT = 0b1_00_00, //'T'
    .ACC = 0b1_00_00, //'T'
    .ACG = 0b1_00_00, //'T'
    .AGA = 0b0_11_10, //'R'
    .AGT = 0b0_11_11, //'S'
    .AGC = 0b0_11_11, //'S'
    .AGG = 0b0_11_10, //'R'
    .TAA = 0b1_01_00, //'X', STOP
    .TAT = 0b1_00_11, //'Y'
    .TAC = 0b1_00_11, //'Y'
    .TAG = 0b1_01_00, //'X', STOP
    .TTA = 0b0_10_01, //'L'
    .TTT = 0b0_01_00, //'F'
    .TTC = 0b0_01_00, //'F'
    .TTG = 0b0_10_01, //'L'
    .TCA = 0b0_11_11, //'S'
    .TCT = 0b0_11_11, //'S'
    .TCC = 0b0_11_11, //'S'
    .TCG = 0b0_11_11, //'S'
    .TGA = 0b1_01_00, //'X', STOP
    .TGT = 0b0_00_01, //'C'
    .TGC = 0b0_00_01, //'C'
    .TGG = 0b1_00_10, //'W'
    .CAA = 0b0_11_01, //'Q'
    .CAT = 0b0_01_10, //'H'
    .CAC = 0b0_01_10, //'H'
    .CAG = 0b0_11_01, //'Q'
    .CTA = 0b0_10_01, //'L'
    .CTT = 0b0_10_01, //'L'
    .CTC = 0b0_10_01, //'L'
    .CTG = 0b0_10_01, //'L'
    .CCA = 0b0_11_00, //'P'
    .CCT = 0b0_11_00, //'P'
    .CCC = 0b0_11_00, //'P'
    .CCG = 0b0_11_00, //'P'
    .CGA = 0b0_11_10, //'R'
    .CGT = 0b0_11_10, //'R'
    .CGC = 0b0_11_10, //'R'
    .CGG = 0b0_11_10, //'R'
    .GAA = 0b0_00_11, //'E'
    .GAT = 0b0_00_10, //'D'
    .GAC = 0b0_00_10, //'D'
    .GAG = 0b0_00_11, //'E'
    .GTA = 0b1_00_01, //'V'
    .GTT = 0b1_00_01, //'V'
    .GTC = 0b1_00_01, //'V'
    .GTG = 0b1_00_01, //'V'
    .GCA = 0b0_00_00, //'A'
    .GCT = 0b0_00_00, //'A'
    .GCC = 0b0_00_00, //'A'
    .GCG = 0b0_00_00, //'A'
    .GGA = 0b0_01_01, //'G'
    .GGT = 0b0_01_01, //'G'
    .GGC = 0b0_01_01, //'G'
    .GGG = 0b0_01_01, //'G'
});

/// Mass for each amino acid
const massMap: std.EnumArray(AminoAcids, f32) = .init(.{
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
    .X = 0.0,
});

/// Convert DNA base from readable sequence to a u2
fn baseConvert(base: u8) DNAError!u2 {
    switch (base) {
        'A' => return 0b00,
        'T' => return 0b01,
        'C' => return 0b10,
        'G' => return 0b11,
        else => return DNAError.IncorrectBase,
    }
}

/// convert u2 to DNA base for printing
fn baseRetrieve(base: u2) u8 {
    switch (base) {
        0b00 => return 'A',
        0b01 => return 'T',
        0b10 => return 'C',
        0b11 => return 'G',
    }
}

/// The six reading frames for a DNA molecule
pub const readingframe = enum { fwd1, fwd2, fwd3, rev1, rev2, rev3 };

/// A structure for storing DNA information.
pub const DNA = struct {
    header: []const u8,
    sequence: []const u2,
    complement: []const u2,
    translation: ?[6][]u5 = null,

    pub fn init(allocator: std.mem.Allocator, header: []const u8, sequence: []const u2) !DNA {
        const h = try allocator.dupe(u8, header);
        errdefer allocator.free(h);

        const s = try allocator.dupe(u2, sequence);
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

    fn reverseComplement(allocator: std.mem.Allocator, forward: []const u2) ![]const u2 {
        var revcomp = try allocator.alloc(u2, forward.len);
        var i = forward.len;
        while (i > 0) : (i -= 1) {
            const newchar: u2 = forward[i - 1] ^ 0b01; // flip the least significant bit
            revcomp[forward.len - i] = newchar;
        }
        return revcomp;
    }

    pub fn format(self: DNA, writer: *Io.Writer) !void {
        const bp = self.sequence.len;
        try writer.print(">{s}|{d}bp\n", .{ self.header, bp });
        var i: usize = 0;
        while (i < self.sequence.len) : (i += 1) {
            try writer.print("{c}", .{baseRetrieve(self.sequence[i])});
            if ((i + 1) % 60 == 0) {
                try writer.print("\n", .{});
            }
        }
        try writer.print("\n", .{});
    }

    pub fn addTranslation(self: *DNA, allocator: std.mem.Allocator) !void {
        var accumulator: [6][]u5 = undefined;
        var j: usize = 0;
        while (j < 6) : (j += 1) {
            var sequence: []const u2 = undefined;
            if (j < 3) {
                sequence = self.sequence;
            } else {
                sequence = self.complement;
            }
            var aminoacids = std.ArrayList(u5).empty;
            defer aminoacids.deinit(allocator);
            var index: usize = j % 3; // 0, 1, 2, 0, 1, 2
            while (index < sequence.len - 2) : (index += 3) {
                const codon: u6 = @as(u6, sequence[index]) << 4 | @as(u6, sequence[index + 1]) << 2 | @as(u6, sequence[index + 2]) << 0;

                const e: Codons = @fromBackingInt(codon);
                try aminoacids.append(allocator, geneticCode.get(e));
            }
            accumulator[j] = try aminoacids.toOwnedSlice(allocator);
        }
        self.translation = accumulator;
    }

    pub fn mapDNA(self: *DNA, allocator: std.mem.Allocator, writer: *Io.Writer, frame: readingframe) !void {
        const frameInt = @backingInt(frame);

        const ruler = "----:----|----:----|----:----|----:----|----:----|----:----|";
        if (self.translation) |value| {
            _ = value;
        } else {
            try self.addTranslation(allocator);
        }
        var selectedFrame: []u5 = undefined;
        if (self.translation) |value| {
            selectedFrame = value[frameInt]; // selects the []u8
        } else {
            unreachable;
        }
        // need a function that takes []u5 and returns []u8 for printing.
        const pSeq = try proteinPrint(allocator, selectedFrame);
        defer allocator.free(pSeq);

        var aminoacids = std.ArrayList(u8).empty;
        defer aminoacids.deinit(allocator);
        switch (frame) {
            .fwd1, .rev1 => {
                for (pSeq) |aa| {
                    try aminoacids.append(allocator, aa);
                    try aminoacids.append(allocator, ' ');
                    try aminoacids.append(allocator, ' ');
                }
            },
            .fwd2, .rev2 => {
                for (pSeq) |aa| {
                    try aminoacids.append(allocator, ' ');
                    try aminoacids.append(allocator, aa);
                    try aminoacids.append(allocator, ' ');
                }
            },
            .fwd3, .rev3 => {
                for (pSeq) |aa| {
                    try aminoacids.append(allocator, ' ');
                    try aminoacids.append(allocator, ' ');
                    try aminoacids.append(allocator, aa);
                }
            },
        }

        var backwards: []const u2 = undefined;
        defer allocator.free(backwards);
        var forwards: []const u2 = undefined;

        if (@backingInt(frame) < 3) {
            forwards = self.sequence;
            backwards = try threeToFive(allocator, self.complement);
        } else {
            backwards = try threeToFive(allocator, self.sequence);
            forwards = self.complement;
        }

        // need function that takes []u2 and returns []u8 for printing
        const forward = try dnaPrint(allocator, forwards);
        defer allocator.free(forward);
        const rev = try dnaPrint(allocator, backwards);
        defer allocator.free(rev);

        var index: usize = 0;
        try writer.print(">{s}->{s}\n", .{ self.header, @tagName(frame) });

        if (self.sequence.len > 60) {
            while (index < self.sequence.len - 60) : (index += 60) {
                try writer.print("{s}\n", .{forward[index .. index + 60]});
                try writer.print("{s} {d:>5}\n", .{ ruler, index + 60 });
                try writer.print("{s}\n", .{rev[index .. index + 60]});
                try writer.print("{s}\n", .{aminoacids.items[index .. index + 60]});
                try writer.print("\n", .{});
            }
        }

        const leftover = self.sequence.len - index;

        try writer.print("{s}\n", .{forward[index..]});
        try writer.print("{s} {d:>5}\n", .{ ruler[0..leftover], index + leftover });
        try writer.print("{s}\n", .{rev[index..]});
        try writer.print("{s}\n", .{aminoacids.items[index..]});
        try writer.print("\n\n", .{});
        try writer.flush();
    }

    fn threeToFive(allocator: std.mem.Allocator, sequence: []const u2) ![]u2 {
        var backwards = try allocator.alloc(u2, sequence.len);
        errdefer allocator.free(backwards);
        var i = sequence.len;
        while (i > 0) : (i -= 1) {
            backwards[sequence.len - i] = sequence[i - 1];
        }

        return backwards;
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

        var seq: []u5 = undefined;

        try writer.print("Potential ORFs larger than {d} amino acids:\n", .{filter});
        if (self.translation) |value| {
            for (0..6) |i| {
                seq = value[i];
                const frame: readingframe = @fromBackingInt(@intCast(i));
                var orfs = std.mem.tokenizeScalar(u5, seq, 0b1_01_00);
                while (true) {
                    if (orfs.next()) |orf| {
                        if (orf.len > filter) {
                            try writer.print("{s}: ", .{@tagName(frame)});
                            for (orf, 1..) |aa, index| {
                                const a: AminoAcids = @fromBackingInt(aa);
                                try writer.print("{s}", .{@tagName(a)});
                                if (index % 60 == 0) {
                                    try writer.print("\n      ", .{});
                                }
                            }
                            try writer.print(" {d}\n", .{orf.len});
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
};

/// A structure for storing protein information.
pub const Protein = struct {
    header: []const u8,
    sequence: []const u5,
    mass: f32,

    pub fn init(allocator: std.mem.Allocator, header: []const u8, sequence: []const u5) !Protein {
        const h = try allocator.dupe(u8, header);
        errdefer allocator.free(h);

        const s = try allocator.dupe(u5, sequence);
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

    fn calculateMass(sequence: []const u5) f32 {
        var mass: f32 = 18.0;
        for (sequence) |aa| {
            const k: AminoAcids = @fromBackingInt(aa);
            if (k == AminoAcids.X) {
                return mass / 1000; // stop codon, we are done
            } else {
                mass += massMap.get(k);
            }
        }
        return mass / 1000;
    }

    pub fn format(self: Protein, writer: *Io.Writer) !void {
        try writer.print(">{s}|{d:.2}kDa\n", .{ self.header, self.mass });
        var i: usize = 0;
        while (i < self.sequence.len) : (i += 1) {
            const a: AminoAcids = @fromBackingInt(self.sequence[i]);
            try writer.print("{s}", .{@tagName(a)});
            if ((i + 1) % 60 == 0) {
                try writer.print("\n", .{});
            }
        }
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

    var sequence = std.ArrayList(u2).empty;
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
                            try sequence.append(allocator, try baseConvert(std.ascii.toUpper(buf[i])));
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
/// This function opens a fasta formatted DNA sequence file, and returns a single DNA struct.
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
    var sequence = std.ArrayList(u2).empty;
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
                            try sequence.append(allocator, try baseConvert(std.ascii.toUpper(buf[i])));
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

    var sequence = std.ArrayList(u5).empty;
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
                            const p: Protein = try .init(allocator, header.items, sequence.items);
                            errdefer p.deinit(allocator);
                            try queue.putOne(io, p);
                            sequence.clearRetainingCapacity();
                            header.clearRetainingCapacity();
                            myState = state.inHeader;
                            continue;
                        }
                        if (buf[i] != '\n') {
                            try sequence.append(allocator, try aaConvert(std.ascii.toUpper(buf[i])));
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

/// Convert amino acid character to u5.
fn aaConvert(aa: u8) ProteinError!u5 {
    switch (aa) {
        'A' => return 0b0_00_00,
        'C' => return 0b0_00_01,
        'D' => return 0b0_00_10,
        'E' => return 0b0_00_11,
        'F' => return 0b0_01_00,
        'G' => return 0b0_01_01,
        'H' => return 0b0_01_10,
        'I' => return 0b0_01_11,
        'K' => return 0b0_10_00,
        'L' => return 0b0_10_01,
        'M' => return 0b0_10_10,
        'N' => return 0b0_10_11,
        'P' => return 0b0_11_00,
        'Q' => return 0b0_11_01,
        'R' => return 0b0_11_10,
        'S' => return 0b0_11_11,
        'T' => return 0b1_00_00,
        'V' => return 0b1_00_01,
        'W' => return 0b1_00_10,
        'Y' => return 0b1_00_11,
        'X' => return 0b1_01_00,
        else => return ProteinError.IncorrectAminoAcid,
    }
}

/// Count sequences in a fasta file.
pub fn countSequencesFasta(io: std.Io, filename: []const u8) !u16 {
    const file = try std.Io.Dir.cwd().openFile(io, filename, .{});
    defer file.close(io);

    var count: u16 = 0;
    var buffer: [1024 * 16]u8 = undefined;
    var file_reader = file.reader(io, &buffer);

    // throw away the blank one at the start
    _ = try file_reader.interface.takeDelimiter('>');
    while (try file_reader.interface.takeDelimiter('>')) |_| {
        count += 1;
    }

    return count;
}

fn proteinPrint(allocator: std.mem.Allocator, input: []const u5) ![]const u8 {
    var rValue = std.ArrayList(u8).empty;
    for (input) |five| {
        const character = @tagName(@as(AminoAcids, @fromBackingInt(five)))[0];
        try rValue.append(allocator, character);
    }

    return rValue.toOwnedSlice(allocator);
}

fn dnaPrint(allocator: std.mem.Allocator, input: []const u2) ![]const u8 {
    var rValue = std.ArrayList(u8).empty;
    for (input) |two| {
        const character = baseRetrieve(two);
        try rValue.append(allocator, character);
    }

    return rValue.toOwnedSlice(allocator);
}

// fn aaRetrieve(aa: u5) u8 {
//     switch (aa) {
//         0b0_00_00 => 'A',
//         0b0_00_01 => 'C',
//         0b0_00_10 => 'D',
//         0b0_00_11 => 'E',
//         0b0_01_00 => 'F',
//         0b0_01_01 => 'G',
//         0b0_01_10 => 'H',
//         0b0_01_11 => 'I',
//         0b0_10_00 => 'K',
//         0b0_10_01 => 'L',
//         0b0_10_10 => 'M',
//         0b0_10_11 => 'N',
//         0b0_11_00 => 'P',
//         0b0_11_01 => 'Q',
//         0b0_11_10 => 'R',
//         0b0_11_11 => 'S',
//         0b1_00_00 => 'T',
//         0b1_00_01 => 'V',
//         0b1_00_10 => 'W',
//         0b1_00_11 => 'Y',
//         0b1_01_00 => 'X',
//         else => return '?',
//     }
// }
