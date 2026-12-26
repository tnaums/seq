//! Structures for storing DNA and protein sequences and methods for
//! manipulation and analysis.
const std = @import("std");
const Io = std.Io;

pub const DNAError = error{
    IncorrectBase,
};

/// Define the 64 codons
pub const Codons = enum(u6) {
    AAA, //0b00_00_00, 0
    AAT, //0b00_00_01, 1
    AAC, //0b00_00_10, 2
    AAG, //0b00_00_11, 3
    ATA, //0b00_01_00, 4
};

/// Map Codons to amino acids
pub const geneticCode: std.EnumArray(Codons, u8) = .init(.{
    .AAA = 'K',
    .AAT = 'N',
    .AAC = 'N',
    .AAG = 'K',
    .ATA = 'I',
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
        std.debug.print("{any}\n", .{revcomp});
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
