//! Structures for storing DNA and protein sequences and methods for
//! manipulation and analysis.
const std = @import("std");
const Io = std.Io;

pub const DNAError = error{
    IncorrectBase,
};

/// Define the 64 codons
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

/// Map Codons to amino acids
pub const geneticCode: std.EnumArray(Codons, u8) = .init(.{
    .AAA = 'K',
    .AAT = 'N',
    .AAC = 'N',
    .AAG = 'K',
    .ATA = 'I',
    .ATT = 'I',
    .ATC = 'I',
    .ATG = 'M',
    .ACA = 'T',
    .ACT = 'T',
    .ACC = 'T',
    .ACG = 'T',
    .AGA = 'R',
    .AGT = 'S',
    .AGC = 'S',
    .AGG = 'R',
    .TAA = '*',
    .TAT = 'Y',
    .TAC = 'Y',
    .TAG = '*',
    .TTA = 'L',
    .TTT = 'F',
    .TTC = 'F',
    .TTG = 'L',
    .TCA = 'S',
    .TCT = 'S',
    .TCC = 'S',
    .TCG = 'S',
    .TGA = '*',
    .TGT = 'C',
    .TGC = 'C',
    .TGG = 'W',
    .CAA = 'Q',
    .CAT = 'H',
    .CAC = 'H',
    .CAG = 'Q',
    .CTA = 'L',
    .CTT = 'L',
    .CTC = 'L',
    .CTG = 'L',
    .CCA = 'P',
    .CCT = 'P',
    .CCC = 'P',
    .CCG = 'P',
    .CGA = 'R',
    .CGT = 'R',
    .CGC = 'R',
    .CGG = 'R',
    .GAA = 'E',
    .GAT = 'D',
    .GAC = 'D',
    .GAG = 'E',
    .GTA = 'V',
    .GTT = 'V',
    .GTC = 'V',
    .GTG = 'V',
    .GCA = 'A',
    .GCT = 'A',
    .GCC = 'A',
    .GCG = 'A',
    .GGA = 'G',
    .GGT = 'G',
    .GGC = 'G',
    .GGG = 'G',
});


/// Convert DNA base into a u2
fn baseConvert(base: u8) DNAError!u2 {
    switch (base) {
        'A' => return 0b00,
        'T' => return 0b01,
        'C' => return 0b10,
        'G' => return 0b11,
        else => return DNAError.IncorrectBase,
    }
}

/// convert u2 back to DNA base
fn baseRetrieve(base: u2) u8 {
    switch (base) {
        0b00 => return 'A',
        0b01 => return 'T',
        0b10 => return 'C',
        0b11 => return 'G',
    }
}

/// A structure for storing DNA information.
pub const DNA = struct {
    header: []const u8,
    sequence: []const u2,
    complement: []const u2,
//    translation: ?[6][]u8 = null,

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
        // if (self.translation) |value| {
        //     for (0..6) |t| {
        //         allocator.free(value[t]);
        //     }
        // }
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
//        std.debug.print("{any}\n", .{revcomp});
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
