//! Structures for storing DNA and protein sequences and methods for
//! manipulation and analysis.
const std = @import("std");
const Io = std.Io;

pub const DNAError = error{
    IncorrectBase,
};

/// Define the 20 amino acids as u5 values.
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

/// Define the 64 codons.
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

/// Map Codons to amino acids as u5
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
            const newchar: u2 = forward[i - 1] ^ 0b01;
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
        while (j < 3) : (j += 1) {
            var aminoacids = std.ArrayList(u5).empty;
            defer aminoacids.deinit(allocator);
            var index: usize = 0 + j;
            while (index < self.sequence.len - 2) : (index += 3) {
                const codon: u6 = @as(u6, self.sequence[index]) << 4 | @as(u6, self.sequence[index + 1]) << 2 | @as(u6, self.sequence[index + 2]) << 0;
                const e: Codons = @fromBackingInt(codon);
                try aminoacids.append(allocator, geneticCode.get(e));
            }
            accumulator[j] = try aminoacids.toOwnedSlice(allocator);
        }
        while (j < 6) : (j += 1) {
            var aminoacids = std.ArrayList(u5).empty;
            defer aminoacids.deinit(allocator);

            var index: usize = j - 3;
            while (index < self.complement.len - 2) : (index += 3) {
                const codon: u6 = @as(u6, self.complement[index]) << 4 | @as(u6, self.complement[index + 1]) << 2 | @as(u6, self.complement[index + 2]) << 0;
                const e: Codons = @fromBackingInt(codon);
                try aminoacids.append(allocator, geneticCode.get(e));
            }
            accumulator[j] = try aminoacids.toOwnedSlice(allocator);
        }
        //      return accumulator;
        self.translation = accumulator;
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
// /// Map Codons to amino acids as u8 ascii
// pub const geneticCode: std.EnumArray(Codons, u8) = .init(.{
//     .AAA = 'K',
//     .AAT = 'N',
//     .AAC = 'N',
//     .AAG = 'K',
//     .ATA = 'I',
//     .ATT = 'I',
//     .ATC = 'I',
//     .ATG = 'M',
//     .ACA = 'T',
//     .ACT = 'T',
//     .ACC = 'T',
//     .ACG = 'T',
//     .AGA = 'R',
//     .AGT = 'S',
//     .AGC = 'S',
//     .AGG = 'R',
//     .TAA = '*',
//     .TAT = 'Y',
//     .TAC = 'Y',
//     .TAG = '*',
//     .TTA = 'L',
//     .TTT = 'F',
//     .TTC = 'F',
//     .TTG = 'L',
//     .TCA = 'S',
//     .TCT = 'S',
//     .TCC = 'S',
//     .TCG = 'S',
//     .TGA = '*',
//     .TGT = 'C',
//     .TGC = 'C',
//     .TGG = 'W',
//     .CAA = 'Q',
//     .CAT = 'H',
//     .CAC = 'H',
//     .CAG = 'Q',
//     .CTA = 'L',
//     .CTT = 'L',
//     .CTC = 'L',
//     .CTG = 'L',
//     .CCA = 'P',
//     .CCT = 'P',
//     .CCC = 'P',
//     .CCG = 'P',
//     .CGA = 'R',
//     .CGT = 'R',
//     .CGC = 'R',
//     .CGG = 'R',
//     .GAA = 'E',
//     .GAT = 'D',
//     .GAC = 'D',
//     .GAG = 'E',
//     .GTA = 'V',
//     .GTT = 'V',
//     .GTC = 'V',
//     .GTG = 'V',
//     .GCA = 'A',
//     .GCT = 'A',
//     .GCC = 'A',
//     .GCG = 'A',
//     .GGA = 'G',
//     .GGT = 'G',
//     .GGC = 'G',
//     .GGG = 'G',
// });
