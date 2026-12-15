package org.broadinstitute.hellbender.utils;

import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLinePluginDescriptor;
import org.broadinstitute.hellbender.Main;
import org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKAnnotationPluginDescriptor;
import org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor;
import org.broadinstitute.hellbender.engine.FeatureManager;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.stream.Collectors;

/**
 * Lists of classes that GATK would otherwise find at startup by scanning packages of the classpath, written to
 * resources at build time (gradle task {@code generateClassIndexes}).
 *
 * Scanning a package loads every class in it, and reads every entry of the jar, so it is most of the time it takes to
 * start a tool. {@link Main} (command line programs), {@link FeatureManager} (feature codecs) and the read filter and
 * annotation plugin descriptors read their index instead, and scan only when the index is missing or was written for
 * other packages.
 *
 * An index is a text resource: a line {@code #packages<TAB>p1,p2,...} naming the packages that were scanned, then one
 * entry per line.
 */
public final class ClassIndex {

    private static final String PACKAGES_KEY = "#packages";

    private ClassIndex() {}

    /**
     * Writes the indexes of {@link Main}, {@link FeatureManager} and the read filter and annotation plugin descriptors.
     * @param args a single argument: the resource root directory to write the indexes under
     */
    public static void main(final String[] args) throws IOException {
        if (args.length != 1) {
            throw new IllegalArgumentException("usage: ClassIndex <resource root directory>");
        }
        final Path root = Paths.get(args[0]);
        Main.writeCommandLineProgramIndex(root);
        FeatureManager.writeCodecIndex(root);
        writePluginIndex(root, new GATKReadFilterPluginDescriptor(Collections.emptyList()));
        writePluginIndex(root, new GATKAnnotationPluginDescriptor(Collections.emptyList(), Collections.emptyList()));
    }

    /**
     * Writes the index of the plugin classes of {@code descriptor}: the classes the command line parser finds when it
     * scans the descriptor's packages, in the order it finds them.
     */
    private static void writePluginIndex(final Path root, final CommandLinePluginDescriptor<?> descriptor) throws IOException {
        final ClassFinder finder = new ClassFinder();
        descriptor.getPackageNames().forEach(p -> finder.find(p, descriptor.getPluginBaseClass()));
        write(root, descriptor.getClass(), pluginIndexName(descriptor), descriptor.getPackageNames(),
                finder.getClasses().stream().map(Class::getName).collect(Collectors.toList()));
    }

    /**
     * For {@link CommandLinePluginDescriptor#getPluginClasses}: the plugin classes of {@code descriptor} from its index,
     * or {@code null} (scan the packages) if there is no index for this descriptor class and its packages, or one of
     * its classes cannot be loaded.
     */
    public static List<Class<?>> readPluginClasses(final CommandLinePluginDescriptor<?> descriptor) {
        return readClasses(descriptor.getClass(), pluginIndexName(descriptor), descriptor.getPackageNames());
    }

    private static String pluginIndexName(final CommandLinePluginDescriptor<?> descriptor) {
        return descriptor.getClass().getSimpleName() + "-plugins.tsv";
    }

    /**
     * @return the classes named in the index resource {@code resourceName} next to {@code anchor}, in index order, or
     * {@code null} if there is no such resource, it was written for packages other than {@code packages}, or one of its
     * classes cannot be loaded
     */
    public static List<Class<?>> readClasses(final Class<?> anchor, final String resourceName, final List<String> packages) {
        final List<String> classNames = read(anchor, resourceName, packages);
        if (classNames == null) {
            return null;
        }
        final List<Class<?>> classes = new ArrayList<>(classNames.size());
        for (final String className : classNames) {
            final Class<?> c = load(className);
            if (c == null) {
                return null;
            }
            classes.add(c);
        }
        return classes;
    }

    /**
     * Writes an index for the resource {@code resourceName} next to {@code anchor} under the resource root {@code root}.
     */
    public static void write(final Path root, final Class<?> anchor, final String resourceName,
                             final List<String> packages, final List<String> entries) throws IOException {
        final Path index = root.resolve(anchor.getPackageName().replace('.', '/')).resolve(resourceName);
        Files.createDirectories(index.getParent());
        final List<String> lines = new ArrayList<>(entries.size() + 1);
        lines.add(PACKAGES_KEY + "\t" + String.join(",", packages));
        lines.addAll(entries);
        Files.write(index, lines, StandardCharsets.UTF_8);
    }

    /**
     * @return the entries of the index resource {@code resourceName} next to {@code anchor}, or {@code null} if there
     * is no such resource or it was written for packages other than {@code packages}
     */
    public static List<String> read(final Class<?> anchor, final String resourceName, final List<String> packages) {
        try (final InputStream in = anchor.getResourceAsStream(resourceName)) {
            return in == null ? null : read(in, packages);
        } catch (final IOException e) {
            throw new UncheckedIOException(e);
        }
    }

    /**
     * @return the entries of the index read from {@code in}, or {@code null} if it was written for packages other
     * than {@code packages}
     */
    public static List<String> read(final InputStream in, final List<String> packages) throws IOException {
        final BufferedReader reader = new BufferedReader(new InputStreamReader(in, StandardCharsets.UTF_8));
        final String header = reader.readLine();
        if (header == null || !header.equals(PACKAGES_KEY + "\t" + String.join(",", packages))) {
            return null;
        }
        final List<String> entries = new ArrayList<>();
        String line;
        while ((line = reader.readLine()) != null) {
            entries.add(line);
        }
        return entries;
    }

    /**
     * Loads, without initializing it, a class named in an index, with the class loader the package scan uses.
     * @return the class, or {@code null} if it cannot be loaded (a stale index)
     */
    public static Class<?> load(final String className) {
        try {
            return Class.forName(className, false, Thread.currentThread().getContextClassLoader());
        } catch (final ClassNotFoundException | LinkageError e) {
            return null;
        }
    }
}
