package org.broadinstitute.hellbender.tools.gvs.extract.parquet;

import org.apache.parquet.io.DelegatingSeekableInputStream;
import org.apache.parquet.io.InputFile;
import org.apache.parquet.io.SeekableInputStream;
import org.broadinstitute.hellbender.utils.io.IOUtils;

import java.io.IOException;
import java.nio.channels.Channels;
import java.nio.channels.SeekableByteChannel;
import java.nio.file.Files;
import java.nio.file.Path;

/**
 * A Parquet {@link InputFile} over a java.nio {@link Path}, so Parquet files can be read from GCS through GATK's
 * existing NIO support (and its retry configuration) as well as from local disk. Parquet issues ranged reads
 * (footer, then the column chunks of the row groups it needs), which map onto channel seeks.
 */
public final class NioParquetInputFile implements InputFile {
    private final Path path;
    private final long length;

    public NioParquetInputFile(final String pathString) throws IOException {
        this.path = IOUtils.getPath(pathString);
        this.length = Files.size(path);
    }

    @Override
    public long getLength() {
        return length;
    }

    @Override
    public SeekableInputStream newStream() throws IOException {
        final SeekableByteChannel channel = Files.newByteChannel(path);
        return new DelegatingSeekableInputStream(Channels.newInputStream(channel)) {
            @Override
            public long getPos() throws IOException {
                return channel.position();
            }

            @Override
            public void seek(final long newPos) throws IOException {
                channel.position(newPos);
            }

            @Override
            public void close() throws IOException {
                try {
                    super.close();
                } finally {
                    channel.close();
                }
            }
        };
    }

    @Override
    public String toString() {
        return path.toUri().toString();
    }
}
