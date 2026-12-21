//! By convention, root.zig is the root source file when making a package.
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

pub const readingframe = enum { fwd1, fwd2, fwd3, };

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
        }

        // Reverse complement in 3' to 5' direction
        const backwards = try threeToFive(allocator, self.complement);
        defer allocator.free(backwards);

        var index: usize = 0;
        try writer.print(">{s}\n\n", .{self.header});
        while (index < self.sequence.len - 60) : (index += 60) {
            try writer.print("{s}\n", .{self.sequence[index .. index + 60]});
            try writer.print("{s} {d:>5}\n", .{ ruler, index + 60 });
            try writer.print("{s}\n", .{backwards[index .. index + 60]});
            try writer.print("{s}\n", .{aminoacids.items[index .. index + 60]});
            try writer.print("\n", .{});
        }
        const leftover = self.sequence.len - index;

        try writer.print("{s}\n", .{self.sequence[index..]});
        //        try writer.print("{s} {d:>5}\n", .{ ruler[0 .. line1.len - 1], index + line1.len - 1 });
        try writer.print("{s} {d:>5}\n", .{ ruler[0 .. leftover], index + leftover });
        try writer.print("{s}\n", .{backwards[index..]});
        try writer.print("{s}\n", .{aminoacids.items[index..]});
        try writer.print("\n\n", .{});        
        try writer.flush();
    }

    pub fn addTranslation(self: *DNA, allocator: std.mem.Allocator) !void {
        self.translation = try self.translate(allocator);
    }

    pub fn printOrfs(self: *DNA, allocator: std.mem.Allocator, io: Io, file: Io.File, cutoff: ?usize) !void {
        var filter: usize = undefined;
        if (cutoff) |value| {
            filter = value;
        } else {
            filter = 0;
        }

        var seq: []u8 = undefined;

        const header = try std.fmt.allocPrint(allocator, "Potential ORFs larger than {d} amino acids:\n", .{filter});
        defer allocator.free(header);
        try file.writeStreamingAll(io, header);
        if (self.translation) |value| {
            for (0..6) |i| {
                seq = value[i];
                var orfs = std.mem.tokenizeScalar(u8, seq, '*');
                while (true) {
                    if (orfs.next()) |orf| {
                        if (orf.len > filter) {
                            const line = try std.fmt.allocPrint(allocator, "frame {d}: {s} {d}\n", .{ i, orf, orf.len });
                            defer allocator.free(line);
                            try file.writeStreamingAll(io, line);
                        }
                    } else {
                        break;
                    }
                }
            }
            try file.writeStreamingAll(io, "\n");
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
};

pub fn parseDNA(io: Io, allocator: std.mem.Allocator, queue: *Io.Queue(DNA), file: Io.File) !void {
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


/// This is a documentation comment to explain the `printAnotherMessage` function below.
///
/// Accepting an `Io.Writer` instance is a handy way to write reusable code.
pub fn printAnotherMessage(writer: *Io.Writer) Io.Writer.Error!void {
    try writer.print("Run `zig build test` to run the tests.\n", .{});
}

pub fn add(a: i32, b: i32) i32 {
    return a + b;
}

test "basic add functionality" {
    try std.testing.expect(add(3, 7) == 10);
}
